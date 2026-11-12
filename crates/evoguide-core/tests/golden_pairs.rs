//! Pair-table parity with `csv_pair_processor` (fixtures from golden/generate.py).

use evoguide_core::fasta::parse_fasta;
use evoguide_core::pairs::{pair_tables, PairTable};

fn fixture(name: &str) -> String {
    std::fs::read_to_string(format!(
        "{}/tests/fixtures/pairs/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

#[test]
fn pair_tables_match_python() {
    let aln = parse_fasta(fixture("input.fasta").as_bytes()).unwrap();
    let t = pair_tables(&aln, 0.5);
    for (table, file, freq_col) in [
        (PairTable::AllNonref, "pairs_pairs_all_nonref.csv", 15),
        (
            PairTable::PositionFiltered,
            "pairs_pairs_position_filtered.csv",
            15,
        ),
        (
            PairTable::FullyFiltered,
            "pairs_pairs_fully_filtered.csv",
            15,
        ),
    ] {
        let mine = t.to_csv(table);
        let gold = fixture(file);
        let (ml, gl): (Vec<&str>, Vec<&str>) = (mine.lines().collect(), gold.lines().collect());
        assert_eq!(ml[0], gl[0], "{file}: header");
        // pandas sorts with an unstable algorithm, so compare row sets...
        let (mut a, mut b) = (ml[1..].to_vec(), gl[1..].to_vec());
        a.sort_unstable();
        b.sort_unstable();
        assert_eq!(a.len(), b.len(), "{file}: row count");
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x, y, "{file}");
        }
        // ...and check the ordering key is non-increasing.
        let freqs: Vec<f64> = ml[1..]
            .iter()
            .map(|l| l.split(',').nth(freq_col).unwrap().parse().unwrap())
            .collect();
        assert!(freqs.windows(2).all(|w| w[0] >= w[1]), "{file}: not sorted");
    }
}
