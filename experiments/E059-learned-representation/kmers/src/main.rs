//! E059: canonical k-mer counts (k = 3, 4, 5) for every contig of at least a minimum length.
//!
//! Matches `binner.features.kmer_counts`: bases A, C, G, T (uppercase after reading, as
//! `binner.io.read_fasta` uppercases) code 0..3; a window holding any other byte is skipped;
//! a k-mer and its reverse complement are one canonical k-mer, and canonical k-mers are
//! numbered in increasing order of their smaller code (NumPy's `np.unique` order).
//!
//! Usage: kmers CONTIGS.fna[.gz] MIN_LENGTH OUT_PREFIX
//! Output: OUT_PREFIX.ids.tsv (id, length; FASTA order, contigs >= MIN_LENGTH) and
//! OUT_PREFIX.u32 (little-endian u32, one row of 32 + 136 + 512 = 680 counts per contig:
//! the 3-mers, then the 4-mers, then the 5-mers).

use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};

const KS: [usize; 3] = [3, 4, 5];

fn canonical_lookup(k: usize) -> (Vec<u32>, usize) {
    let n = 1usize << (2 * k);
    let mut canon = vec![0usize; n];
    for code in 0..n {
        let mut rc = 0usize;
        for j in 0..k {
            let digit = (code >> (2 * j)) & 3; // digits from the last base backwards
            rc = (rc << 2) | (3 - digit);
        }
        canon[code] = code.min(rc);
    }
    let mut uniq: Vec<usize> = canon.clone();
    uniq.sort_unstable();
    uniq.dedup();
    let lookup = canon
        .iter()
        .map(|c| uniq.binary_search(c).unwrap() as u32)
        .collect();
    (lookup, uniq.len())
}

fn count(seq: &[u8], lookups: &[(Vec<u32>, usize)], width: usize) -> Vec<u32> {
    let mut out = vec![0u32; width];
    let mut offset = 0;
    for (ki, &k) in KS.iter().enumerate() {
        let (lookup, n_canon) = &lookups[ki];
        let mask = (1usize << (2 * k)) - 1;
        let mut code = 0usize;
        let mut valid = 0usize; // consecutive valid bases ending here
        for &b in seq {
            let d = match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => {
                    valid = 0;
                    code = 0;
                    continue;
                }
            };
            code = ((code << 2) | d) & mask;
            valid += 1;
            if valid >= k {
                out[offset + lookup[code] as usize] += 1;
            }
        }
        offset += n_canon;
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 4 {
        eprintln!("usage: kmers CONTIGS.fna[.gz] MIN_LENGTH OUT_PREFIX");
        std::process::exit(2);
    }
    let min_len: usize = args[2].parse().expect("MIN_LENGTH");
    let file = File::open(&args[1]).expect("open contigs");
    let reader: Box<dyn Read> = if args[1].ends_with(".gz") {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let reader = BufReader::with_capacity(1 << 22, reader);
    let lookups: Vec<(Vec<u32>, usize)> = KS.iter().map(|&k| canonical_lookup(k)).collect();
    let width: usize = lookups.iter().map(|l| l.1).sum();
    assert_eq!(width, 680);
    let mut ids_out = BufWriter::new(File::create(format!("{}.ids.tsv", args[3])).unwrap());
    let mut counts_out = BufWriter::new(File::create(format!("{}.u32", args[3])).unwrap());

    let mut batch: Vec<(String, Vec<u8>)> = Vec::new();
    let mut batch_bp = 0usize;
    let mut name: Option<String> = None;
    let mut seq: Vec<u8> = Vec::new();
    let mut written = 0usize;
    let flush = |batch: &mut Vec<(String, Vec<u8>)>,
                 ids_out: &mut BufWriter<File>,
                 counts_out: &mut BufWriter<File>,
                 written: &mut usize| {
        let rows: Vec<Vec<u32>> = batch
            .par_iter()
            .map(|(_, s)| count(s, &lookups, width))
            .collect();
        for ((id, s), row) in batch.iter().zip(rows.iter()) {
            writeln!(ids_out, "{}\t{}", id, s.len()).unwrap();
            for v in row {
                counts_out.write_all(&v.to_le_bytes()).unwrap();
            }
            *written += 1;
        }
        batch.clear();
    };
    for line in reader.lines() {
        let line = line.expect("read");
        let line = line.trim_end();
        if let Some(header) = line.strip_prefix('>') {
            if let Some(n) = name.take() {
                if seq.len() >= min_len {
                    batch_bp += seq.len();
                    batch.push((n, std::mem::take(&mut seq)));
                }
                seq.clear();
            }
            name = Some(header.split_whitespace().next().unwrap_or("").to_string());
            if batch_bp > 200_000_000 {
                flush(&mut batch, &mut ids_out, &mut counts_out, &mut written);
                batch_bp = 0;
            }
        } else {
            seq.extend(line.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if let Some(n) = name.take() {
        if seq.len() >= min_len {
            batch.push((n, std::mem::take(&mut seq)));
        }
    }
    flush(&mut batch, &mut ids_out, &mut counts_out, &mut written);
    eprintln!("{} contigs >= {} bp", written, min_len);
}
