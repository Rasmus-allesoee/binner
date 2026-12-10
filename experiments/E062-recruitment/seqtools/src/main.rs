//! E062: sequence tools for the recruitment experiment.
//!
//! Subcommands:
//! - `kmers CONTIGS MIN MAX OUT`: canonical 4- and 5-mer counts of every contig with
//!   MIN <= length < MAX, numbered as `binner.features.kmer_counts` numbers them (E059's
//!   `kmers`: A, C, G, T code 0..3, uppercase; a window with any other byte is skipped;
//!   canonical k-mers in increasing order of their smaller code). Writes OUT.ids.tsv
//!   (id, length; FASTA order) and OUT.u16 (little-endian u16, saturating; one row of
//!   136 + 512 = 648 counts per contig: the 4-mers, then the 5-mers).
//! - `fragments CONTIGS LIST OUT`: the same 648 counts for sub-sequences. LIST is a TSV
//!   of `contig<TAB>start<TAB>length` (0-based start); OUT.u16 has one row per line of
//!   LIST, in its order.
//! - `anchors CONTIGS BINS MIN SCALED SEP OUT`: FracMinHash anchors across assemblies.
//!   Canonical 31-mers are hashed (splitmix64 of the 2-bit code) and kept when the hash
//!   is below 2^64 / SCALED. BINS is a TSV `contig<TAB>bin` of binned contigs. For every
//!   contig of at least MIN bp, the kept hashes it shares with each bin of *another*
//!   sample (the contig name's prefix before SEP) are counted, each distinct hash once
//!   per bin. OUT.tsv: `contig, length, hashes, bin:shared,...` (bins sharing >= 2
//!   hashes, most first, at most 8).

use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};

const KS: [usize; 2] = [4, 5];
const WIDTH: usize = 136 + 512;
const K_ANCHOR: usize = 31;

fn open(path: &str) -> Box<dyn BufRead> {
    let file = File::open(path).unwrap_or_else(|_| panic!("open {path}"));
    let reader: Box<dyn Read> = if path.ends_with(".gz") {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    Box::new(BufReader::with_capacity(1 << 22, reader))
}

/// Calls `f(name, seq)` for every record (uppercased sequence).
fn each_record<F: FnMut(String, Vec<u8>)>(path: &str, mut f: F) {
    let mut name: Option<String> = None;
    let mut seq: Vec<u8> = Vec::new();
    for line in open(path).lines() {
        let line = line.expect("read");
        let line = line.trim_end();
        if let Some(header) = line.strip_prefix('>') {
            if let Some(n) = name.take() {
                f(n, std::mem::take(&mut seq));
            }
            name = Some(header.split_whitespace().next().unwrap_or("").to_string());
        } else {
            seq.extend(line.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if let Some(n) = name.take() {
        f(n, seq);
    }
}

fn canonical_lookup(k: usize) -> (Vec<u32>, usize) {
    let n = 1usize << (2 * k);
    let mut canon = vec![0usize; n];
    for code in 0..n {
        let mut rc = 0usize;
        for j in 0..k {
            let digit = (code >> (2 * j)) & 3;
            rc = (rc << 2) | (3 - digit);
        }
        canon[code] = code.min(rc);
    }
    let mut uniq: Vec<usize> = canon.clone();
    uniq.sort_unstable();
    uniq.dedup();
    let lookup = canon.iter().map(|c| uniq.binary_search(c).unwrap() as u32).collect();
    (lookup, uniq.len())
}

fn code_of(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn count(seq: &[u8], lookups: &[(Vec<u32>, usize)]) -> Vec<u16> {
    let mut out = vec![0u16; WIDTH];
    let mut offset = 0;
    for (ki, &k) in KS.iter().enumerate() {
        let (lookup, n_canon) = &lookups[ki];
        let mask = (1usize << (2 * k)) - 1;
        let (mut code, mut valid) = (0usize, 0usize);
        for &b in seq {
            match code_of(b) {
                Some(d) => {
                    code = ((code << 2) | d) & mask;
                    valid += 1;
                    if valid >= k {
                        let slot = &mut out[offset + lookup[code] as usize];
                        *slot = slot.saturating_add(1);
                    }
                }
                None => {
                    valid = 0;
                    code = 0;
                }
            }
        }
        offset += n_canon;
    }
    out
}

fn write_rows(out: &mut BufWriter<File>, rows: &[Vec<u16>]) {
    for row in rows {
        for v in row {
            out.write_all(&v.to_le_bytes()).unwrap();
        }
    }
}

fn cmd_kmers(args: &[String]) {
    let (path, min, max, prefix) = (&args[0], args[1].parse::<usize>().unwrap(),
                                    args[2].parse::<usize>().unwrap(), &args[3]);
    let lookups: Vec<(Vec<u32>, usize)> = KS.iter().map(|&k| canonical_lookup(k)).collect();
    let mut ids = BufWriter::new(File::create(format!("{prefix}.ids.tsv")).unwrap());
    let mut counts = BufWriter::new(File::create(format!("{prefix}.u16")).unwrap());
    let mut batch: Vec<(String, Vec<u8>)> = Vec::new();
    let mut batch_bp = 0usize;
    let mut written = 0usize;
    let mut flush = |batch: &mut Vec<(String, Vec<u8>)>| {
        let rows: Vec<Vec<u16>> = batch.par_iter().map(|(_, s)| count(s, &lookups)).collect();
        for (id, s) in batch.iter() {
            writeln!(ids, "{}\t{}", id, s.len()).unwrap();
        }
        write_rows(&mut counts, &rows);
        written += batch.len();
        batch.clear();
    };
    each_record(path, |name, seq| {
        if seq.len() >= min && seq.len() < max {
            batch_bp += seq.len();
            batch.push((name, seq));
            if batch_bp > 200_000_000 {
                flush(&mut batch);
                batch_bp = 0;
            }
        }
    });
    flush(&mut batch);
    eprintln!("{written} contigs in [{min}, {max})");
}

fn cmd_fragments(args: &[String]) {
    let (path, list, prefix) = (&args[0], &args[1], &args[2]);
    let mut wanted: Vec<(String, usize, usize)> = Vec::new();
    for line in open(list).lines() {
        let line = line.unwrap();
        let f: Vec<&str> = line.split('\t').collect();
        wanted.push((f[0].to_string(), f[1].parse().unwrap(), f[2].parse().unwrap()));
    }
    let names: std::collections::HashSet<String> = wanted.iter().map(|w| w.0.clone()).collect();
    let mut seqs: HashMap<String, Vec<u8>> = HashMap::new();
    each_record(path, |name, seq| {
        if names.contains(&name) {
            seqs.insert(name, seq);
        }
    });
    let lookups: Vec<(Vec<u32>, usize)> = KS.iter().map(|&k| canonical_lookup(k)).collect();
    let rows: Vec<Vec<u16>> = wanted
        .par_iter()
        .map(|(c, start, len)| {
            let s = seqs.get(c).unwrap_or_else(|| panic!("no contig {c}"));
            assert!(start + len <= s.len(), "fragment beyond {c}");
            count(&s[*start..start + len], &lookups)
        })
        .collect();
    let mut out = BufWriter::new(File::create(format!("{prefix}.u16")).unwrap());
    write_rows(&mut out, &rows);
    eprintln!("{} fragments", rows.len());
}

fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E3779B97F4A7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
    x ^ (x >> 31)
}

/// Distinct kept FracMinHash values of a sequence's canonical 31-mers, sorted.
fn sketch(seq: &[u8], threshold: u64) -> Vec<u64> {
    let mask: u64 = (1u64 << (2 * K_ANCHOR)) - 1;
    let shift = 2 * (K_ANCHOR as u64 - 1);
    let (mut fwd, mut rev, mut valid) = (0u64, 0u64, 0usize);
    let mut out = Vec::new();
    for &b in seq {
        match code_of(b) {
            Some(d) => {
                let d = d as u64;
                fwd = ((fwd << 2) | d) & mask;
                rev = (rev >> 2) | ((3 - d) << shift);
                valid += 1;
                if valid >= K_ANCHOR {
                    let h = splitmix64(fwd.min(rev));
                    if h < threshold {
                        out.push(h);
                    }
                }
            }
            None => {
                valid = 0;
                fwd = 0;
                rev = 0;
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

fn cmd_anchors(args: &[String]) {
    let (path, bins_path, min, scaled, sep, prefix) = (
        &args[0], &args[1], args[2].parse::<usize>().unwrap(),
        args[3].parse::<u64>().unwrap(), args[4].as_bytes()[0], &args[5],
    );
    let threshold = u64::MAX / scaled;
    let sample_of = |name: &str| -> String {
        let b = name.as_bytes();
        match b.iter().position(|&x| x == sep) {
            Some(i) => name[..i].to_string(),
            None => String::new(),
        }
    };
    // Bins: contig -> bin index; bin index -> name and sample index.
    let mut bin_index: HashMap<String, u32> = HashMap::new();
    let mut bin_names: Vec<String> = Vec::new();
    let mut contig_bin: HashMap<String, u32> = HashMap::new();
    for line in open(bins_path).lines() {
        let line = line.unwrap();
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 2 || f[0] == "contig_id" {
            continue;
        }
        let next = bin_names.len() as u32;
        let b = *bin_index.entry(f[1].to_string()).or_insert_with(|| {
            bin_names.push(f[1].to_string());
            next
        });
        contig_bin.insert(f[0].to_string(), b);
    }
    let mut sample_index: HashMap<String, u32> = HashMap::new();
    let mut bin_sample = vec![u32::MAX; bin_names.len()];
    // Read every contig >= min; sketch in batches.
    let mut records: Vec<(String, usize, u32, Vec<u64>)> = Vec::new(); // name, len, sample, sketch
    let mut batch: Vec<(String, Vec<u8>)> = Vec::new();
    let mut batch_bp = 0usize;
    let flush = |batch: &mut Vec<(String, Vec<u8>)>,
                     records: &mut Vec<(String, usize, u32, Vec<u64>)>,
                     sample_index: &mut HashMap<String, u32>| {
        let sk: Vec<Vec<u64>> = batch.par_iter().map(|(_, s)| sketch(s, threshold)).collect();
        for ((name, s), h) in batch.drain(..).zip(sk) {
            let next = sample_index.len() as u32;
            let si = *sample_index.entry(sample_of(&name)).or_insert(next);
            records.push((name, s.len(), si, h));
        }
    };
    each_record(path, |name, seq| {
        if seq.len() >= min {
            batch_bp += seq.len();
            batch.push((name, seq));
            if batch_bp > 200_000_000 {
                flush(&mut batch, &mut records, &mut sample_index);
                batch_bp = 0;
            }
        }
    });
    flush(&mut batch, &mut records, &mut sample_index);
    // Index of binned hashes: (hash, bin), distinct.
    let mut index: Vec<(u64, u32)> = Vec::new();
    for (name, _, si, h) in &records {
        if let Some(&b) = contig_bin.get(name) {
            bin_sample[b as usize] = *si;
            index.extend(h.iter().map(|&x| (x, b)));
        }
    }
    index.par_sort_unstable();
    index.dedup();
    eprintln!("{} contigs sketched, {} binned hashes indexed", records.len(), index.len());
    let lines: Vec<String> = records
        .par_iter()
        .map(|(name, len, si, h)| {
            let mut shared: HashMap<u32, u32> = HashMap::new();
            for &x in h {
                let lo = index.partition_point(|e| e.0 < x);
                let mut j = lo;
                while j < index.len() && index[j].0 == x {
                    let b = index[j].1;
                    if bin_sample[b as usize] != *si {
                        *shared.entry(b).or_insert(0) += 1;
                    }
                    j += 1;
                }
            }
            let mut top: Vec<(u32, u32)> = shared.into_iter().filter(|e| e.1 >= 2).collect();
            top.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
            top.truncate(8);
            let hits: Vec<String> =
                top.iter().map(|(b, n)| format!("{}:{}", bin_names[*b as usize], n)).collect();
            format!("{}\t{}\t{}\t{}", name, len, h.len(), hits.join(","))
        })
        .collect();
    let mut out = BufWriter::new(File::create(format!("{prefix}.tsv")).unwrap());
    writeln!(out, "contig\tlength\thashes\thits").unwrap();
    for l in lines {
        writeln!(out, "{l}").unwrap();
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let usage = "usage: seqtools kmers CONTIGS MIN MAX OUT | fragments CONTIGS LIST OUT | \
                 anchors CONTIGS BINS MIN SCALED SEP OUT";
    match args.get(1).map(String::as_str) {
        Some("kmers") if args.len() == 6 => cmd_kmers(&args[2..]),
        Some("fragments") if args.len() == 5 => cmd_fragments(&args[2..]),
        Some("anchors") if args.len() == 8 => cmd_anchors(&args[2..]),
        _ => {
            eprintln!("{usage}");
            std::process::exit(2);
        }
    }
}
