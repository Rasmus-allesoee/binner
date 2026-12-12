//! E065: cross-sample overlap linking, a virtual co-assembly of per-sample contigs.
//!
//! A genome at 1-2x coverage breaks at different random places in each sample, so another
//! sample's contig often spans the gap. This tool finds exact overlaps between the contigs
//! of a multi-split dataset, keeps the unambiguous ones and merges the contigs they connect
//! into *pieces*. Truth-free.
//!
//! Usage: linker CONTIGS SEPARATOR MIN_OVERLAP OUT
//!
//! Method.
//! 1. Index the first and last 31-mer of every contig. Scan all contigs; where an end 31-mer
//!    of t lies in q, place t on q (either strand) and keep the overlap if the two agree on
//!    every base of it and it is at least MIN_OVERLAP long (a dovetail or a containment).
//! 2. For each contig end, collect the contigs that overlap it and reach beyond it. The end
//!    is *ambiguous* if two of them disagree on a base beyond it (a strain or a repeat), if
//!    two come from one sample, or if one comes from the contig's own sample: an assembler
//!    would have merged two contigs of one genome there, so the sequence is shared by
//!    two genomes or repeated.
//! 3. A dovetail is a link if both ends it joins are unambiguous; a containment if both ends
//!    of the contained contig are (an end that coincides with the container's needs
//!    nothing). Links' connected components are the pieces.
//! 4. Each piece is laid out from its longest contig along the links. A contig that two
//!    paths place differently keeps its first place and counts as a layout conflict.
//!
//! Outputs: OUT.tsv (contig, length, piece, offset in the piece, strand), OUT.links.tsv
//! (contig a, contig b, kind, overlap) and OUT.fna (the pieces, named P<n>, longest
//! first). Counts go to stderr.

use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

const K: usize = 31;
const MASK: u64 = (1 << (2 * K)) - 1;
const COMPARE: usize = 10_000; // bases beyond an end that extenders must agree on

fn open(path: &str) -> Box<dyn BufRead> {
    let file = File::open(path).unwrap_or_else(|_| panic!("open {path}"));
    let reader: Box<dyn Read> = if path.ends_with(".gz") {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    Box::new(BufReader::with_capacity(1 << 22, reader))
}

fn code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

struct Contigs {
    names: Vec<String>,
    sample: Vec<u16>,
    start: Vec<u64>, // n + 1 offsets into seq
    seq: Vec<u8>,    // 0-3, 4 for other bases
}

impl Contigs {
    fn read(path: &str, sep: u8) -> Contigs {
        let mut c = Contigs { names: vec![], sample: vec![], start: vec![0], seq: vec![] };
        let mut samples: Vec<String> = vec![];
        let mut reader = open(path);
        let mut line = Vec::new();
        loop {
            line.clear();
            if reader.read_until(b'\n', &mut line).expect("read") == 0 {
                break;
            }
            while matches!(line.last(), Some(b'\n' | b'\r')) {
                line.pop();
            }
            if line.first() == Some(&b'>') {
                if !c.names.is_empty() {
                    c.start.push(c.seq.len() as u64);
                }
                let name = String::from_utf8_lossy(&line[1..]);
                let name = name.split_whitespace().next().unwrap_or("").to_string();
                let cut = name.bytes().position(|b| b == sep).expect("no sample separator");
                let s = match samples.iter().position(|x| x == &name[..cut]) {
                    Some(i) => i,
                    None => {
                        samples.push(name[..cut].to_string());
                        samples.len() - 1
                    }
                };
                c.sample.push(s as u16);
                c.names.push(name);
            } else {
                c.seq.extend(line.iter().map(|&b| code(b)));
            }
        }
        c.start.push(c.seq.len() as u64);
        c
    }
    fn n(&self) -> usize {
        self.names.len()
    }
    fn len(&self, i: usize) -> usize {
        (self.start[i + 1] - self.start[i]) as usize
    }
    fn get(&self, i: usize) -> &[u8] {
        &self.seq[self.start[i] as usize..self.start[i + 1] as usize]
    }
    /// Base `p` of contig i read on the given strand (true: reverse complement).
    #[inline]
    fn base(&self, i: usize, rc: bool, p: usize) -> u8 {
        let s = self.get(i);
        if rc {
            let b = s[s.len() - 1 - p];
            if b < 4 { 3 - b } else { b }
        } else {
            s[p]
        }
    }
}

/// Canonical code of a 31-mer and whether it is the forward strand's; None with an N.
fn kmer(s: &[u8]) -> Option<(u64, bool)> {
    let (mut f, mut r) = (0u64, 0u64);
    for (j, &b) in s.iter().enumerate() {
        if b > 3 {
            return None;
        }
        f = (f << 2) | b as u64;
        r |= ((3 - b) as u64) << (2 * j);
    }
    Some((f.min(r), f <= r))
}

fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
    x ^ (x >> 31)
}

#[derive(Clone, Copy)]
struct End {
    key: u64,
    contig: u32,
    suffix: bool,
    forward: bool,
}

/// t placed on q: base 0 of t (on strand `rc`) sits at `offset` in q's coordinates.
#[derive(Clone, Copy)]
struct Overlap {
    q: u32,
    t: u32,
    offset: i64,
    rc: bool,
}

/// Overlaps of contig q with every contig whose end 31-mer it holds (each pair once).
fn scan(c: &Contigs, q: usize, ends: &[End], filter: &[u64], bits: u32, min: usize,
        out: &mut Vec<Overlap>) {
    let s = c.get(q);
    let lq = s.len() as i64;
    let (mut f, mut r, mut run) = (0u64, 0u64, 0usize);
    for (p, &b) in s.iter().enumerate() {
        if b > 3 {
            run = 0;
            continue;
        }
        f = ((f << 2) | b as u64) & MASK;
        r = (r >> 2) | (((3 - b) as u64) << (2 * (K - 1)));
        run += 1;
        if run < K {
            continue;
        }
        let key = f.min(r);
        let h = mix(key) >> (64 - bits);
        if filter[(h >> 6) as usize] >> (h & 63) & 1 == 0 {
            continue;
        }
        let forward = f <= r;
        let at = (p + 1 - K) as i64;
        let mut j = ends.partition_point(|e| e.key < key);
        while j < ends.len() && ends[j].key == key {
            let e = ends[j];
            j += 1;
            let t = e.contig as usize;
            if t == q {
                continue;
            }
            let lt = c.len(t) as i64;
            let rc = e.forward != forward;
            // where the 31-mer sits in t on that strand
            let inside = if e.suffix != rc { lt - K as i64 } else { 0 };
            let offset = at - inside;
            let (lo, hi) = (offset.max(0), (offset + lt).min(lq));
            if ((hi - lo) as usize) < min {
                continue;
            }
            // Every overlap is met two or four times; keep one meeting.
            let inside_q = offset >= 0 && offset + lt <= lq;
            let holds_q = offset <= 0 && offset + lt >= lq;
            let keep = match (inside_q, holds_q) {
                (true, true) => q < t && !e.suffix, // the same span
                (false, true) => false,             // met as a containment when t is scanned
                (true, false) => !e.suffix,         // met by both ends of t
                (false, false) => q < t,            // a dovetail, met once from each side
            };
            if !keep {
                continue;
            }
            let agree = (lo..hi).all(|x| {
                let b = s[x as usize];
                b < 4 && b == c.base(t, rc, (x - offset) as usize)
            });
            if agree {
                out.push(Overlap { q: q as u32, t: t as u32, offset, rc });
            }
        }
    }
}

/// The other contig of an overlap, in the coordinates of one contig read forward.
#[derive(Clone, Copy)]
struct Neighbour {
    other: u32,
    offset: i64,
    rc: bool,
}

/// Ambiguity of a contig's left or right end from its neighbours reaching beyond it.
fn ambiguous(c: &Contigs, i: usize, near: &[Neighbour], right: bool) -> bool {
    let li = c.len(i) as i64;
    let beyond: Vec<(Neighbour, i64)> = near
        .iter()
        .map(|&x| {
            let lo = c.len(x.other as usize) as i64;
            (x, if right { x.offset + lo - li } else { -x.offset })
        })
        .filter(|&(_, e)| e > 0)
        .collect();
    if beyond.is_empty() {
        return false;
    }
    for (a, (x, _)) in beyond.iter().enumerate() {
        let s = c.sample[x.other as usize];
        if s == c.sample[i] || beyond[..a].iter().any(|(y, _)| c.sample[y.other as usize] == s) {
            return true;
        }
    }
    let (far, reach) = *beyond.iter().max_by_key(|&&(_, e)| e).unwrap();
    let base = |x: &Neighbour, d: i64| {
        let p = if right { li + d } else { -1 - d };
        c.base(x.other as usize, x.rc, (p - x.offset) as usize)
    };
    beyond.iter().any(|(x, e)| {
        x.other != far.other && (0..(*e).min(reach).min(COMPARE as i64)).any(|d| base(x, d) != base(&far, d))
    })
}

fn find(root: &mut [u32], mut i: u32) -> u32 {
    while root[i as usize] != i {
        root[i as usize] = root[root[i as usize] as usize];
        i = root[i as usize];
    }
    i
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 5 {
        eprintln!("usage: linker CONTIGS SEPARATOR MIN_OVERLAP OUT");
        std::process::exit(2);
    }
    let clock = Instant::now();
    let min: usize = args[3].parse().expect("MIN_OVERLAP");
    assert!(min >= K, "MIN_OVERLAP must be at least {K}");
    let c = Contigs::read(&args[1], args[2].as_bytes()[0]);
    let n = c.n();
    eprintln!("{n} contigs, {} bp, read in {:.0} s", c.seq.len(), clock.elapsed().as_secs_f64());

    let mut ends: Vec<End> = (0..n)
        .into_par_iter()
        .flat_map_iter(|i| {
            let s = c.get(i);
            let mut v = Vec::with_capacity(2);
            if s.len() >= K {
                for (suffix, part) in [(false, &s[..K]), (true, &s[s.len() - K..])] {
                    if let Some((key, forward)) = kmer(part) {
                        v.push(End { key, contig: i as u32, suffix, forward });
                    }
                }
            }
            v
        })
        .collect();
    ends.par_sort_unstable_by_key(|e| (e.key, e.contig, e.suffix));
    let bits = ((ends.len().max(1) * 128).next_power_of_two().trailing_zeros()).clamp(10, 36);
    let filter: Vec<AtomicU64> = (0..(1usize << (bits - 6))).map(|_| AtomicU64::new(0)).collect();
    ends.par_iter().for_each(|e| {
        let h = mix(e.key) >> (64 - bits);
        filter[(h >> 6) as usize].fetch_or(1 << (h & 63), Ordering::Relaxed);
    });
    let filter: Vec<u64> = filter.into_iter().map(|x| x.into_inner()).collect();
    eprintln!("{} contig ends indexed at {:.0} s", ends.len(), clock.elapsed().as_secs_f64());

    let overlaps: Vec<Overlap> = (0..n)
        .into_par_iter()
        .fold(Vec::new, |mut v, q| {
            scan(&c, q, &ends, &filter, bits, min, &mut v);
            v
        })
        .reduce(Vec::new, |mut a, mut b| {
            if a.len() < b.len() {
                std::mem::swap(&mut a, &mut b);
            }
            a.append(&mut b);
            a
        });
    drop(filter);
    drop(ends);
    eprintln!("{} exact overlaps at {:.0} s", overlaps.len(), clock.elapsed().as_secs_f64());

    // Neighbours of every contig, both directions, in its own forward coordinates.
    let mut first = vec![0u64; n + 1];
    for o in &overlaps {
        first[o.q as usize + 1] += 1;
        first[o.t as usize + 1] += 1;
    }
    for i in 0..n {
        first[i + 1] += first[i];
    }
    let mut near = vec![Neighbour { other: 0, offset: 0, rc: false }; overlaps.len() * 2];
    let mut fill = first.clone();
    for o in &overlaps {
        let (lq, lt) = (c.len(o.q as usize) as i64, c.len(o.t as usize) as i64);
        near[fill[o.q as usize] as usize] = Neighbour { other: o.t, offset: o.offset, rc: o.rc };
        fill[o.q as usize] += 1;
        let back = if o.rc { o.offset + lt - lq } else { -o.offset };
        near[fill[o.t as usize] as usize] = Neighbour { other: o.q, offset: back, rc: o.rc };
        fill[o.t as usize] += 1;
    }
    drop(fill);
    let of = |i: usize| &near[first[i] as usize..first[i + 1] as usize];
    let blocked: Vec<[bool; 2]> = (0..n)
        .into_par_iter()
        .map(|i| [ambiguous(&c, i, of(i), false), ambiguous(&c, i, of(i), true)])
        .collect();
    let count = |e: usize| blocked.iter().filter(|b| b[e]).count();
    eprintln!("ambiguous ends: {} left, {} right at {:.0} s", count(0), count(1),
              clock.elapsed().as_secs_f64());

    // Links.
    let accepted: Vec<(Overlap, bool, usize)> = overlaps
        .par_iter()
        .filter_map(|o| {
            let (q, t) = (o.q as usize, o.t as usize);
            let (lq, lt) = (c.len(q) as i64, c.len(t) as i64);
            let overlap = ((o.offset + lt).min(lq) - o.offset.max(0)) as usize;
            let contained = o.offset >= 0 && o.offset + lt <= lq;
            // t's end that points left or right on q
            let (tl, tr) = if o.rc { (1, 0) } else { (0, 1) };
            let ok = if contained {
                (o.offset == 0 || !blocked[t][tl]) && (o.offset + lt == lq || !blocked[t][tr])
                    && c.sample[q] != c.sample[t]
            } else if o.offset > 0 {
                !blocked[q][1] && !blocked[t][tl]
            } else {
                !blocked[q][0] && !blocked[t][tr]
            };
            ok.then_some((*o, contained, overlap))
        })
        .collect();
    drop(near);
    let mut root: Vec<u32> = (0..n as u32).collect();
    for (o, _, _) in &accepted {
        let (a, b) = (find(&mut root, o.q), find(&mut root, o.t));
        if a != b {
            root[a.max(b) as usize] = a.min(b);
        }
    }
    let inside = accepted.iter().filter(|x| x.1).count();
    eprintln!("{} links ({inside} containments, {} dovetails) at {:.0} s", accepted.len(),
              accepted.len() - inside, clock.elapsed().as_secs_f64());

    // Layout: breadth first from each piece's longest contig, along links only.
    let mut first = vec![0u64; n + 1];
    for (o, _, _) in &accepted {
        first[o.q as usize + 1] += 1;
        first[o.t as usize + 1] += 1;
    }
    for i in 0..n {
        first[i + 1] += first[i];
    }
    let mut near = vec![Neighbour { other: 0, offset: 0, rc: false }; accepted.len() * 2];
    let mut fill = first.clone();
    for (o, _, _) in &accepted {
        let (lq, lt) = (c.len(o.q as usize) as i64, c.len(o.t as usize) as i64);
        near[fill[o.q as usize] as usize] = Neighbour { other: o.t, offset: o.offset, rc: o.rc };
        fill[o.q as usize] += 1;
        let back = if o.rc { o.offset + lt - lq } else { -o.offset };
        near[fill[o.t as usize] as usize] = Neighbour { other: o.q, offset: back, rc: o.rc };
        fill[o.t as usize] += 1;
    }
    let mut order: Vec<u32> = (0..n as u32).collect();
    order.par_sort_unstable_by_key(|&i| (std::cmp::Reverse(c.len(i as usize)), i));
    let mut place: Vec<(u32, i64, bool)> = vec![(u32::MAX, 0, false); n]; // piece, offset, rc
    let mut pieces: Vec<(Vec<u32>, i64, i64)> = vec![]; // members, lowest start, highest end
    let mut conflicts = 0u64;
    for &s in &order {
        if place[s as usize].0 != u32::MAX {
            continue;
        }
        let id = pieces.len() as u32;
        place[s as usize] = (id, 0, false);
        let mut members = vec![s];
        let (mut lo, mut hi) = (0i64, c.len(s as usize) as i64);
        let mut head = 0;
        while head < members.len() {
            let i = members[head] as usize;
            head += 1;
            let (_, at, rc) = place[i];
            let li = c.len(i) as i64;
            for x in &near[first[i] as usize..first[i + 1] as usize] {
                let j = x.other as usize;
                let lj = c.len(j) as i64;
                let off = if rc { at + li - x.offset - lj } else { at + x.offset };
                let orc = rc != x.rc;
                if place[j].0 == u32::MAX {
                    place[j] = (id, off, orc);
                    members.push(j as u32);
                    lo = lo.min(off);
                    hi = hi.max(off + lj);
                } else if place[j].1 != off || place[j].2 != orc {
                    conflicts += 1;
                }
            }
        }
        pieces.push((members, lo, hi));
    }
    let mut rank: Vec<u32> = (0..pieces.len() as u32).collect();
    rank.par_sort_by_key(|&p| (std::cmp::Reverse(pieces[p as usize].2 - pieces[p as usize].1), p));
    let mut name = vec![0u32; pieces.len()];
    for (new, &old) in rank.iter().enumerate() {
        name[old as usize] = new as u32;
    }
    let multi = pieces.iter().filter(|p| p.0.len() > 1).count();
    eprintln!("{} pieces, {multi} of several contigs; {conflicts} layout conflicts at {:.0} s",
              pieces.len(), clock.elapsed().as_secs_f64());

    let prefix = &args[4];
    let mut out = BufWriter::with_capacity(1 << 22, File::create(format!("{prefix}.tsv")).unwrap());
    writeln!(out, "contig\tlength\tpiece\toffset\tstrand").unwrap();
    for i in 0..n {
        let (p, at, rc) = place[i];
        writeln!(out, "{}\t{}\tP{}\t{}\t{}", c.names[i], c.len(i), name[p as usize],
                 at - pieces[p as usize].1, if rc { '-' } else { '+' }).unwrap();
    }
    out.flush().unwrap();
    let mut out =
        BufWriter::with_capacity(1 << 22, File::create(format!("{prefix}.links.tsv")).unwrap());
    for (o, contained, overlap) in &accepted {
        writeln!(out, "{}\t{}\t{}\t{overlap}", c.names[o.q as usize], c.names[o.t as usize],
                 if *contained { "in" } else { "end" }).unwrap();
    }
    out.flush().unwrap();
    let mut out = BufWriter::with_capacity(1 << 22, File::create(format!("{prefix}.fna")).unwrap());
    let mut line: Vec<u8> = vec![];
    for (new, &old) in rank.iter().enumerate() {
        let (members, lo, hi) = &pieces[old as usize];
        line.clear();
        line.resize((hi - lo) as usize, b'N');
        for &m in members.iter().rev() {
            let (_, at, rc) = place[m as usize];
            let from = (at - lo) as usize;
            for p in 0..c.len(m as usize) {
                line[from + p] = b"ACGTN"[c.base(m as usize, rc, p) as usize];
            }
        }
        writeln!(out, ">P{new}").unwrap();
        out.write_all(&line).unwrap();
        out.write_all(b"\n").unwrap();
    }
    out.flush().unwrap();
    eprintln!("written at {:.0} s", clock.elapsed().as_secs_f64());
}
