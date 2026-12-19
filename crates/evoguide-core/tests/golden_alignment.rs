//! Lower-case handling parity with `evoguide.fasta` (fixtures from golden/generate.py).
//!
//! The same alignment written as A3M and as A2M must give the same processed
//! alignment, and plain FASTA with lower-case letters must keep them as residues.

use evoguide_core::fasta::{parse_alignment, Lowercase};

fn fixture(name: &str) -> String {
    std::fs::read_to_string(format!(
        "{}/tests/fixtures/alignment/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

/// Pull `"key": value` out of the Python-written report JSON.
fn field(json: &str, key: &str) -> String {
    let at = json
        .find(&format!("\"{key}\":"))
        .unwrap_or_else(|| panic!("key {key} missing"));
    let rest = json[at + key.len() + 3..].trim_start();
    let end = rest
        .find([',', '\n'])
        .unwrap_or(rest.len());
    rest[..end].trim().trim_matches('"').to_string()
}

fn check(file: &str) -> String {
    let stem = file.replace('.', "_");
    let (aln, report) =
        parse_alignment(fixture(file).as_bytes(), Lowercase::Auto, Some(file)).unwrap();
    assert_eq!(
        aln.to_fasta(),
        fixture(&format!("expected_{stem}.fasta")),
        "{file}: processed alignment"
    );
    let want = fixture(&format!("expected_{stem}.json"));
    for (key, got) in [
        ("format", report.format.to_string()),
        ("policy", report.policy.to_string()),
        ("requested", report.requested.to_string()),
        ("reason", report.reason.to_string()),
        ("guessed", report.guessed.to_string()),
        ("n_columns", report.n_columns.to_string()),
        ("n_sequences", report.n_sequences.to_string()),
        ("lowercase_chars", report.lowercase_chars.to_string()),
        ("removed_columns", report.removed_columns.to_string()),
        ("removed_chars", report.removed_chars.to_string()),
    ] {
        assert_eq!(field(&want, key), got, "{file}: {key}");
    }
    aln.to_fasta()
}

#[test]
fn a3m_and_a2m_match_python_and_each_other() {
    let a3m = check("inserts.a3m");
    let a2m = check("inserts.a2m");
    assert_eq!(a3m, a2m, "A3M and A2M forms of the same data must agree");
}

#[test]
fn ambiguous_lowercase_is_kept_as_residues() {
    let text = check("lowercase.fasta");
    // Sequence lines only: headers legitimately contain lower-case letters.
    for line in text.lines().filter(|l| !l.starts_with('>')) {
        assert!(
            !line.chars().any(|c| c.is_ascii_lowercase()),
            "lower-case left in sequence: {line}"
        );
    }
    let (_, report) = parse_alignment(
        fixture("lowercase.fasta").as_bytes(),
        Lowercase::Auto,
        Some("lowercase.fasta"),
    )
    .unwrap();
    assert!(report.guessed, "the fallback must be flagged as a guess");
    assert_eq!(report.warnings.len(), 1, "and must warn");
}

#[test]
fn explicit_policy_overrides_the_extension() {
    // The same A3M file read as plain residues keeps the insertions, so the rows
    // no longer line up and the parser says so rather than scoring nonsense.
    let err = parse_alignment(
        fixture("inserts.a3m").as_bytes(),
        Lowercase::Residue,
        Some("inserts.a3m"),
    )
    .unwrap_err();
    assert!(err.to_string().contains("same length"), "{err}");
}
