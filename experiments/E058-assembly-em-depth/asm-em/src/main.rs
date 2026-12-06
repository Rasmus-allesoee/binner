//! asm-em (E058): per-assembly EM depth from strobealign `--aemb` equivalence classes.
//!
//! Inputs:
//! - CONTIGS: the reference FASTA (plain or gzipped). Its order is the order of the contig
//!   indices in the classes file.
//! - CLASSES: one sample's equivalence classes, as E057's patched strobealign writes them
//!   (gzipped TSV: mate-1 bases, mate-2 bases, then the placements of the read or pair as
//!   contig indices `c1,c2,c1,c2,...`; a single read is `c,c` with mate-2 bases 0).
//!
//! Output (stdout), one line per contig in reference order, in bases per bp with six
//! decimals:
//! - contig name;
//! - plain: the class's bases split 1/n over all n placements (strobealign `--aemb`);
//! - asm-split: the placements are grouped by the assembly of their mate-1 contig (the name's
//!   prefix before SEPARATOR: `S0C12` -> `S0`); every group receives the class's full bases,
//!   split 1/n over the group's placements, as if the reads were mapped to each assembly alone;
//! - asm-em: the same groups, with the bases split by EM inside each group.
//!
//! The EM is E057's `assembly_em.py`: a placement's share is proportional to
//! sqrt(theta(c1) * theta(c2)), theta being the contig's bases per bp (an even split if all are
//! zero); groups with one placement never move; it starts from asm-split, and stops when the
//! bases moved by the EM change by less than TOLERANCE x all bases between two iterations
//! (half the L1 difference), or after MAX iterations. Statistics go to stderr as one JSON line.
//!
//! Usage: asm-em CONTIGS CLASSES [--separator C] [--max-iterations 1000] [--tolerance 1e-6]
//!        [--threads N] > OUT.tsv

use std::collections::HashMap;
use std::error::Error;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::time::Instant;

use flate2::read::MultiGzDecoder;
use rayon::prelude::*;

type Result<T> = std::result::Result<T, Box<dyn Error>>;

struct Args {
    contigs: String,
    classes: String,
    separator: char,
    max_iterations: usize,
    tolerance: f64,
    threads: usize,
}

fn parse_args() -> Result<Args> {
    let mut positional = Vec::new();
    let mut args = Args {
        contigs: String::new(),
        classes: String::new(),
        separator: 'C',
        max_iterations: 1000,
        tolerance: 1e-6,
        threads: 0,
    };
    let mut it = std::env::args().skip(1);
    while let Some(a) = it.next() {
        let mut value = || it.next().ok_or_else(|| format!("{a} needs a value"));
        match a.as_str() {
            "--separator" => {
                let v = value()?;
                let mut chars = v.chars();
                args.separator = chars.next().ok_or("empty separator")?;
                if chars.next().is_some() {
                    return Err("the separator must be one character".into());
                }
            }
            "--max-iterations" => args.max_iterations = value()?.parse()?,
            "--tolerance" => args.tolerance = value()?.parse()?,
            "--threads" => args.threads = value()?.parse()?,
            "-h" | "--help" => {
                eprintln!("usage: asm-em CONTIGS CLASSES [--separator C] [--max-iterations 1000] [--tolerance 1e-6] [--threads N]");
                std::process::exit(0);
            }
            _ if a.starts_with("--") => return Err(format!("unknown option {a}").into()),
            _ => positional.push(a),
        }
    }
    if positional.len() != 2 {
        return Err("usage: asm-em CONTIGS CLASSES [options] (see --help)".into());
    }
    args.classes = positional.pop().unwrap();
    args.contigs = positional.pop().unwrap();
    Ok(args)
}

/// A buffered reader that decompresses gzip (single or multi-member) when the file is gzipped.
fn open(path: &str) -> Result<Box<dyn BufRead>> {
    let mut file = File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let mut magic = [0u8; 2];
    let n = file.read(&mut magic)?;
    file.seek(SeekFrom::Start(0))?;
    let reader: Box<dyn Read> = if n == 2 && magic == [0x1f, 0x8b] {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    Ok(Box::new(BufReader::with_capacity(1 << 22, reader)))
}

/// Contig names (up to the first whitespace) and lengths, in file order.
fn read_fasta(path: &str) -> Result<(Vec<String>, Vec<f64>)> {
    let mut names = Vec::new();
    let mut lengths: Vec<f64> = Vec::new();
    let mut reader = open(path)?;
    let mut line = Vec::new();
    let mut current = 0u64;
    loop {
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.first() == Some(&b'>') {
            if !names.is_empty() {
                lengths.push(current as f64);
            }
            let header = std::str::from_utf8(&line[1..])?;
            names.push(header.split_whitespace().next().unwrap_or("").to_string());
            current = 0;
        } else {
            current += line.len() as u64;
        }
    }
    if !names.is_empty() {
        lengths.push(current as f64);
    }
    Ok((names, lengths))
}

/// One assembly's placements of the groups with more than one placement, laid out group by
/// group, as contig indices local to the assembly (contig - the assembly's first contig).
#[derive(Default)]
struct Groups {
    c1: Vec<u32>,
    c2: Vec<u32>,
    /// Group k holds placements start[k]..start[k + 1].
    start: Vec<usize>,
    bases1: Vec<f64>,
    bases2: Vec<f64>,
}

struct Parsed {
    plain: Vec<f64>,
    split: Vec<f64>,
    fixed: Vec<f64>,
    /// Per assembly.
    groups: Vec<Groups>,
    total: f64,
    classes: usize,
    placements: usize,
    single_groups: usize,
}

fn parse_index(field: &[u8], n: usize) -> Result<u32> {
    let mut v: u64 = 0;
    if field.is_empty() {
        return Err("empty contig index".into());
    }
    for &b in field {
        if !b.is_ascii_digit() {
            return Err(format!("bad contig index {:?}", String::from_utf8_lossy(field)).into());
        }
        v = v * 10 + (b - b'0') as u64;
    }
    if v as usize >= n {
        return Err(format!("contig index {v} out of range ({n} contigs)").into());
    }
    Ok(v as u32)
}

/// Reads one sample's classes. `asm` is each contig's assembly, `first` each assembly's first
/// contig (assemblies are contiguous blocks of the reference).
fn read_classes(path: &str, asm: &[u32], first: &[usize]) -> Result<Parsed> {
    let n = asm.len();
    let mut out = Parsed {
        plain: vec![0.0; n],
        split: vec![0.0; n],
        fixed: vec![0.0; n],
        groups: (0..first.len())
            .map(|_| Groups { start: vec![0], ..Default::default() })
            .collect(),
        total: 0.0,
        classes: 0,
        placements: 0,
        single_groups: 0,
    };
    let mut reader = open(path)?;
    let mut line = Vec::new();
    let mut placements: Vec<(u32, u32, u32)> = Vec::new(); // (assembly, c1, c2)
    loop {
        line.clear();
        if reader.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        let mut fields = line.splitn(3, |&b| b == b'\t');
        let (f1, f2, f3) = match (fields.next(), fields.next(), fields.next()) {
            (Some(a), Some(b), Some(c)) => (a, b, c),
            _ => return Err(format!("{path}: line {} has fewer than 3 fields", out.classes + 1).into()),
        };
        let b1: f64 = std::str::from_utf8(f1)?.parse()?;
        let b2: f64 = std::str::from_utf8(f2)?.parse()?;
        placements.clear();
        let mut indices = f3.split(|&b| b == b',');
        while let Some(a) = indices.next() {
            let b = indices.next().ok_or_else(|| format!("{path}: odd number of contig indices"))?;
            let (c1, c2) = (parse_index(a, n)?, parse_index(b, n)?);
            if asm[c1 as usize] != asm[c2 as usize] {
                return Err(format!(
                    "{path}: a pair placed across two assemblies (contigs {c1}, {c2}); \
                     per-assembly EM is undefined for it"
                )
                .into());
            }
            placements.push((asm[c1 as usize], c1, c2));
        }
        out.classes += 1;
        out.placements += placements.len();
        // Plain: 1/n over all placements of the class.
        let n_all = placements.len() as f64;
        for &(_, c1, c2) in &placements {
            out.plain[c1 as usize] += b1 / n_all;
            out.plain[c2 as usize] += b2 / n_all;
        }
        // Groups: the class's placements in one assembly.
        placements.sort_by_key(|&(a, _, _)| a); // stable: keeps the file's order inside
        let mut i = 0;
        while i < placements.len() {
            let a = placements[i].0;
            let mut j = i + 1;
            while j < placements.len() && placements[j].0 == a {
                j += 1;
            }
            let m = (j - i) as f64;
            out.total += b1 + b2;
            if j - i == 1 {
                let (_, c1, c2) = placements[i];
                out.fixed[c1 as usize] += b1;
                out.fixed[c2 as usize] += b2;
                out.split[c1 as usize] += b1;
                out.split[c2 as usize] += b2;
                out.single_groups += 1;
            } else {
                let lo = first[a as usize] as u32;
                let g = &mut out.groups[a as usize];
                for &(_, c1, c2) in &placements[i..j] {
                    out.split[c1 as usize] += b1 / m;
                    out.split[c2 as usize] += b2 / m;
                    g.c1.push(c1 - lo);
                    g.c2.push(c2 - lo);
                }
                g.bases1.push(b1);
                g.bases2.push(b2);
                g.start.push(g.c1.len());
            }
            i = j;
        }
    }
    Ok(out)
}

/// EM inside each group; returns theta (bases per bp), iterations run, and the last change
/// (bases moved differently from the iteration before, as a share of all bases).
///
/// Groups never span assemblies, so each assembly is one task on its own slice of contigs:
/// the result does not depend on the thread count, and each task stays in cache.
fn em(
    parsed: &Parsed,
    lengths: &[f64],
    first: &[usize],
    max_iterations: usize,
    tolerance: f64,
) -> (Vec<f64>, usize, f64) {
    let n = lengths.len();
    let theta_of = |bases: &[f64]| -> Vec<f64> {
        bases.iter().zip(lengths).map(|(b, l)| if *l > 0.0 { b / l } else { 0.0 }).collect()
    };
    let mut theta = theta_of(&parsed.split);
    let mut moved = vec![0f64; n];
    let mut prev: Option<Vec<f64>> = None;
    let mut last_change = f64::NAN;
    for it in 1..=max_iterations {
        // Split `moved` into the assemblies' slices.
        let mut slices: Vec<(&mut [f64], usize)> = Vec::with_capacity(first.len());
        let mut rest: &mut [f64] = &mut moved;
        for a in 0..first.len() {
            let end = if a + 1 < first.len() { first[a + 1] } else { n };
            let (head, tail) = rest.split_at_mut(end - first[a]);
            slices.push((head, a));
            rest = tail;
        }
        slices.into_par_iter().for_each(|(out, a)| {
            out.iter_mut().for_each(|x| *x = 0.0);
            let g = &parsed.groups[a];
            let th = &theta[first[a]..first[a] + out.len()];
            let mut w: Vec<f64> = Vec::new();
            for k in 0..g.bases1.len() {
                let (s, e) = (g.start[k], g.start[k + 1]);
                w.clear();
                let mut sum = 0.0;
                for j in s..e {
                    let x = (th[g.c1[j] as usize] * th[g.c2[j] as usize]).sqrt();
                    w.push(x);
                    sum += x;
                }
                let (b1, b2) = (g.bases1[k], g.bases2[k]);
                let even = 1.0 / (e - s) as f64;
                for (j, x) in (s..e).zip(&w) {
                    let share = if sum > 0.0 { x / sum } else { even };
                    out[g.c1[j] as usize] += b1 * share;
                    out[g.c2[j] as usize] += b2 * share;
                }
            }
        });
        theta = moved
            .par_iter()
            .zip(&parsed.fixed)
            .zip(lengths)
            .map(|((m, f), l)| if *l > 0.0 { (f + m) / l } else { 0.0 })
            .collect();
        if let Some(prev) = &prev {
            let change: f64 = moved.par_iter().zip(prev).map(|(a, b)| (a - b).abs()).sum::<f64>() / 2.0;
            last_change = change / parsed.total;
            if change < tolerance * parsed.total {
                return (theta, it, last_change);
            }
        }
        match &mut prev {
            Some(prev) => prev.copy_from_slice(&moved),
            None => prev = Some(moved.clone()),
        }
    }
    (theta, max_iterations, last_change)
}

fn main() -> Result<()> {
    let args = parse_args()?;
    if args.threads > 0 {
        rayon::ThreadPoolBuilder::new().num_threads(args.threads).build_global()?;
    }
    let t0 = Instant::now();
    let (names, lengths) = read_fasta(&args.contigs)?;
    // Assemblies: the name's prefix before the separator, in contiguous blocks of the reference.
    let mut asm: Vec<u32> = Vec::with_capacity(names.len());
    let mut first: Vec<usize> = Vec::new();
    let mut seen: HashMap<String, u32> = HashMap::new();
    let mut previous: Option<&str> = None;
    for (i, name) in names.iter().enumerate() {
        let prefix = name.split_once(args.separator).map_or(name.as_str(), |(a, _)| a);
        if previous != Some(prefix) {
            if seen.contains_key(prefix) {
                return Err(format!("assembly {prefix} is not one block of the reference (contig {i})").into());
            }
            seen.insert(prefix.to_string(), first.len() as u32);
            first.push(i);
            previous = Some(prefix);
        }
        asm.push((first.len() - 1) as u32);
    }
    let t_fasta = t0.elapsed().as_secs_f64();
    let parsed = read_classes(&args.classes, &asm, &first)?;
    let t_classes = t0.elapsed().as_secs_f64() - t_fasta;
    let (theta, iterations, last_change) = em(&parsed, &lengths, &first, args.max_iterations, args.tolerance);
    let t_em = t0.elapsed().as_secs_f64() - t_fasta - t_classes;

    let stdout = io::stdout();
    let mut out = BufWriter::with_capacity(1 << 22, stdout.lock());
    for i in 0..names.len() {
        let l = lengths[i].max(1.0);
        writeln!(
            out,
            "{}\t{:.6}\t{:.6}\t{:.6}",
            names[i],
            parsed.plain[i] / l,
            parsed.split[i] / l,
            theta[i]
        )?;
    }
    out.flush()?;
    let em_groups: usize = parsed.groups.iter().map(|g| g.bases1.len()).sum();
    let em_placements: usize = parsed.groups.iter().map(|g| g.c1.len()).sum();
    eprintln!(
        "{{\"contigs\": {}, \"assemblies\": {}, \"classes\": {}, \"placements\": {}, \
         \"single_placement_groups\": {}, \"em_groups\": {}, \"em_placements\": {}, \
         \"iterations\": {}, \"last_change\": {:e}, \"seconds_fasta\": {:.1}, \
         \"seconds_classes\": {:.1}, \"seconds_em\": {:.1}, \"threads\": {}}}",
        names.len(),
        first.len(),
        parsed.classes,
        parsed.placements,
        parsed.single_groups,
        em_groups,
        em_placements,
        iterations,
        last_change,
        t_fasta,
        t_classes,
        t_em,
        rayon::current_num_threads()
    );
    Ok(())
}
