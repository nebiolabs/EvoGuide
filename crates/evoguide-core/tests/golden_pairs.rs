//! Pair-table parity with `csv_pair_processor` (fixtures from golden/generate.py).

use evoguide_core::coevo::resolve_reference;
use evoguide_core::fasta::parse_fasta;
use evoguide_core::pairs::{pair_tables, PairTable};

fn fixture(name: &str) -> String {
    std::fs::read_to_string(format!(
        "{}/tests/fixtures/pairs/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

fn check(prefix: &str, reference: Option<&str>) {
    let aln = parse_fasta(fixture("input.fasta").as_bytes()).unwrap();
    let reference = resolve_reference(&aln, reference).unwrap();
    let t = pair_tables(&aln, 0.5, reference);
    for (table, suffix) in [
        (PairTable::AllNonref, "all_nonref"),
        (PairTable::PositionFiltered, "position_filtered"),
        (PairTable::FullyFiltered, "fully_filtered"),
    ] {
        let file = format!("{prefix}_pairs_{suffix}.csv");
        // Both implementations sort stably, so rows must match in order.
        assert_eq!(t.to_csv(table), fixture(&file), "{file}");
    }
}

#[test]
fn pair_tables_match_python() {
    check("pairs", None);
}

#[test]
fn pair_tables_honour_reference() {
    let input = fixture("input.fasta");
    let header = input.lines().filter(|l| l.starts_with('>')).nth(3).unwrap();
    check("pairs_ref3", Some(header[1..].trim()));
}
