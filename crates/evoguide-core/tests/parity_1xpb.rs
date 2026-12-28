//! Parity against the TensorFlow CLI on the bundled 1XPB example.
//!
//! Golden file: `tests/fixtures/coevo/1xpb_coevolution_contacts.csv`, produced by
//! `evoguide-coevo` with default options on `examples/alignments/coevo/1XPB_aln.fasta`.
//! Both are regression fixtures, pinned here and deliberately independent of
//! `examples/reports/`, which tracks whatever the worked example currently uses.
//! Runs only in release builds (`cargo test --release`); a debug build is too slow
//! for 100 iterations.

use std::collections::{HashMap, HashSet};
use std::path::PathBuf;

use evoguide_core::coevo::{self, CoevoOptions};
use evoguide_core::fasta::parse_fasta;

fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn read_golden() -> Vec<((usize, usize), f64)> {
    let text = std::fs::read_to_string(
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/coevo/1xpb_coevolution_contacts.csv"),
    )
    .unwrap();
    text.lines()
        .skip(1)
        .map(|line| {
            let f: Vec<&str> = line.split(',').collect();
            (
                (f[0].parse().unwrap(), f[1].parse().unwrap()),
                f[2].parse().unwrap(),
            )
        })
        .collect()
}

fn ranks(x: &[f64]) -> Vec<f64> {
    let mut idx: Vec<usize> = (0..x.len()).collect();
    idx.sort_by(|&a, &b| x[a].partial_cmp(&x[b]).unwrap());
    let mut r = vec![0.0; x.len()];
    let mut i = 0;
    while i < idx.len() {
        let mut j = i;
        while j + 1 < idx.len() && x[idx[j + 1]] == x[idx[i]] {
            j += 1;
        }
        let avg = (i + j) as f64 / 2.0;
        for k in i..=j {
            r[idx[k]] = avg;
        }
        i = j + 1;
    }
    r
}

fn pearson(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        sab += (x - ma) * (y - mb);
        saa += (x - ma).powi(2);
        sbb += (y - mb).powi(2);
    }
    sab / (saa * sbb).sqrt()
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow in debug builds; run with --release")]
fn matches_tensorflow_cli_on_1xpb() {
    let bytes = std::fs::read(repo().join("examples/alignments/coevo/1XPB_aln.fasta")).unwrap();
    let aln = parse_fasta(&bytes).unwrap();
    let result = coevo::run(&aln, &CoevoOptions::default(), &mut |_, _| true)
        .unwrap()
        .unwrap();
    let golden = read_golden();
    assert_eq!(result.contacts.len(), golden.len());

    let mine: HashMap<(usize, usize), f64> = result
        .contacts
        .iter()
        .map(|c| ((c.msa_i, c.msa_j), c.zscore))
        .collect();
    let (mut a, mut b) = (Vec::new(), Vec::new());
    for (k, z) in &golden {
        a.push(*z);
        b.push(*mine.get(k).expect("pair missing from Rust output"));
    }
    let r = pearson(&a, &b);
    let rho = pearson(&ranks(&a), &ranks(&b));
    assert!(r > 0.9999, "pearson {r}");
    assert!(rho > 0.99, "spearman {rho}");

    let l = result.msa.l;
    for k in [l / 2, l] {
        let g: HashSet<_> = golden[..k].iter().map(|x| x.0).collect();
        let m: HashSet<_> = result.contacts[..k]
            .iter()
            .map(|c| (c.msa_i, c.msa_j))
            .collect();
        let overlap = g.intersection(&m).count() as f64 / k as f64;
        assert!(overlap >= 0.95, "top-{k} overlap {overlap}");
    }
    // Reference labels follow the CLI format.
    assert_eq!(result.contacts[0].ref_i.as_deref(), Some("V59"));
    assert_eq!(result.contacts[0].ref_j.as_deref(), Some("A159"));
}

/// `alignment_depth.json` from the Python CLI on the same file, default options:
/// `neff` 1.1, `reference_length` 263, `neff_per_l` 0.004185, `level` "low".
/// Only the MSA is built here, so this runs in a debug build too.
#[test]
fn depth_matches_cli_on_1xpb() {
    let bytes = std::fs::read(repo().join("examples/alignments/coevo/1XPB_aln.fasta")).unwrap();
    let aln = parse_fasta(&bytes).unwrap();
    let opts = CoevoOptions::default();
    let (reference, msa) = coevo::prepare(&aln, &opts).unwrap();
    let depth = coevo::AlignmentDepth::new(&aln, reference, &msa, &opts.filter);

    assert_eq!(depth.reference_length, 263);
    assert_eq!(depth.modeled_columns, 263);
    assert_eq!(depth.n_sequences, 498);
    // The CLI sums float64 weights, this crate sums f32 weights into f64: ~2e-9 apart.
    assert!(
        (depth.neff - 1.100_766_322_792_806_4).abs() < 1e-6,
        "neff {}",
        depth.neff
    );
    assert!(
        (depth.neff_per_l - 0.004_185).abs() < 1e-6,
        "neff/L {}",
        depth.neff_per_l
    );
    assert_eq!(depth.level(), "low");

    let json = depth.to_json();
    for expected in [
        "\"neff\": 1.1",
        "\"reference_length\": 263",
        "\"neff_per_l\": 0.004185",
        "\"level\": \"low\"",
        "\"usable_min\": 1.0",
        "\"reliable_min\": 5.0",
        "\"modeled_columns\": 263",
        "\"filter_on_ref\": true",
    ] {
        assert!(json.contains(expected), "{expected} missing from {json}");
    }
}
