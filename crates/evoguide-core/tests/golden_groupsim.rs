//! GroupSim parity with the Python implementation (fixtures from golden/generate.py).

use evoguide_core::fasta::parse_fasta;
use evoguide_core::groupsim::{
    parse_groups_table, score_1d, score_2d, GroupSimOptions, GsMsa, Matrix, Method,
};

fn fixture(name: &str) -> String {
    std::fs::read_to_string(format!(
        "{}/tests/fixtures/groupsim/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

fn msa(file: &str) -> GsMsa {
    GsMsa::new(&parse_fasta(fixture(file).as_bytes()).unwrap())
}

fn groups(file: &str) -> Vec<(String, Vec<String>)> {
    let delim = if file.ends_with(".tsv") { '\t' } else { ',' };
    parse_groups_table(&fixture(file), delim).unwrap()
}

/// Mirrors the `cases` dict in golden/generate.py.
fn case(name: &str, m: &GsMsa) -> (String, GroupSimOptions) {
    let mut o = GroupSimOptions::default();
    let g = match name {
        "a" => "groups2.csv",
        "b" => {
            o.method = Method::Original;
            o.matrix = Matrix::Blosum62;
            o.include_gaps = true;
            o.cons_win_len = 0;
            o.normalize = false;
            "groups2.csv"
        }
        "c" => {
            o.matrix = Matrix::Blosum62;
            o.group_gap_cutoff = 0.4;
            o.column_gap_cutoff = 0.2;
            o.cons_win_len = 2;
            o.lamb = 0.5;
            o.reference = Some(m.names[9].clone());
            o.ref_positions_only = true;
            "groups3.tsv"
        }
        "d" => {
            o.method = Method::Original;
            o.normalize = false;
            "groups3.tsv"
        }
        // The GroupSim builder page's settings (also run against the page's own
        // scorer in webapp/e2e/engine.test.mjs); see `cases` in golden/generate.py.
        b if b.starts_with("builder_") => {
            o.ref_positions_only = true;
            if matches!(b, "builder_a" | "builder_b" | "builder_c" | "builder_g") {
                o.method = Method::Original;
            }
            if matches!(b, "builder_a" | "builder_b" | "builder_c" | "builder_f") {
                o.normalize = false;
            }
            match b {
                "builder_b" => {
                    o.group_gap_cutoff = 0.4;
                    o.column_gap_cutoff = 0.0;
                    o.cons_win_len = 2;
                    o.lamb = 0.0;
                    o.reference = Some(m.names[9].clone());
                }
                "builder_e" => {
                    o.group_gap_cutoff = 0.4;
                    o.column_gap_cutoff = 0.2;
                    o.cons_win_len = 2;
                    o.lamb = 0.5;
                    o.reference = Some(m.names[9].clone());
                }
                _ => {}
            }
            if matches!(b, "builder_a" | "builder_c" | "builder_d") {
                "groups2.csv"
            } else {
                "groups3.tsv"
            }
        }
        _ => unreachable!(),
    };
    (g.to_string(), o)
}

fn assert_same_csv(actual: &str, expected: &str, label: &str) {
    let (a, e): (Vec<&str>, Vec<&str>) = (actual.lines().collect(), expected.lines().collect());
    for (k, (x, y)) in a.iter().zip(&e).enumerate() {
        assert_eq!(x, y, "{label}: first difference at line {}", k + 1);
    }
    assert_eq!(a.len(), e.len(), "{label}: line count");
}

#[test]
fn groups_files_parse() {
    let g2 = groups("groups2.csv");
    assert_eq!(
        g2.iter().map(|g| g.0.as_str()).collect::<Vec<_>>(),
        ["Sub1", "Sub2"]
    );
    assert_eq!((g2[0].1.len(), g2[1].1.len()), (8, 11));
    let g3 = groups("groups3.tsv");
    assert_eq!(g3.iter().map(|g| g.1.len()).collect::<Vec<_>>(), [8, 5, 6]);
}

#[test]
fn one_dimensional_matches_python() {
    let m = msa("cbm9.fasta");
    let ambig = msa("cbm9_ambig.fasta");
    let builder = [
        "builder_a",
        "builder_b",
        "builder_c",
        "builder_d",
        "builder_e",
        "builder_f",
        "builder_g",
    ];
    for name in ["a", "b", "c", "d"].into_iter().chain(builder) {
        let (g, o) = case(name, &m);
        let aln = if matches!(name, "builder_c" | "builder_f") {
            &ambig
        } else {
            &m
        };
        let r = score_1d(aln, &groups(&g), &o).unwrap();
        assert_same_csv(
            &r.to_csv(),
            &fixture(&format!("case_{name}_1d.csv")),
            &format!("case {name} 1D"),
        );
    }
}

#[test]
fn two_dimensional_matches_python() {
    let full = msa("cbm9.fasta");
    let m = msa("cbm9_80.fasta");
    for name in ["a", "c"] {
        let (g, o) = case(name, &full);
        let r = score_2d(&m, &groups(&g), &o).unwrap();
        assert_same_csv(
            &r.to_csv(true),
            &fixture(&format!("case_{name}_2d.csv")),
            &format!("case {name} 2D"),
        );
    }
}

#[test]
fn missing_members_are_reported() {
    let m = msa("cbm9.fasta");
    let bad = vec![
        ("A".to_string(), vec!["nope".to_string()]),
        ("B".to_string(), vec![m.names[0].clone()]),
    ];
    let err = score_1d(&m, &bad, &GroupSimOptions::default()).unwrap_err();
    assert!(err.to_string().contains("nope"));
}
