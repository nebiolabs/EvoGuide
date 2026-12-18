//! Structure-distance parity with the biotite-based CLI (fixtures from golden/generate.py).

use evoguide_core::structure::{distances_csv, parse_structure, Format};

fn fixture(name: &str) -> String {
    std::fs::read_to_string(format!(
        "{}/tests/fixtures/structure/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

#[test]
fn distances_match_python() {
    for (ext, format) in [("pdb", Format::Pdb), ("cif", Format::Cif)] {
        let text = fixture(&format!("mini.{ext}"));
        for (label, chains) in [("all", None), ("A", Some(vec!["A".to_string()]))] {
            let residues = parse_structure(&text, format, chains.as_deref()).unwrap();
            for sep in [0, 2] {
                let expected = fixture(&format!("expected_{ext}_{label}_sep{sep}.csv"));
                assert_eq!(
                    distances_csv(&residues, sep),
                    expected,
                    "{ext} {label} sep{sep}"
                );
            }
        }
    }
}

#[test]
fn rejects_unknown_extension() {
    assert!(Format::from_name("model.xyz").is_err());
    assert_eq!(Format::from_name("1ABC.CIF").unwrap(), Format::Cif);
    assert_eq!(Format::from_name("model.mmcif").unwrap(), Format::Cif);
    assert_eq!(Format::from_name("pdb1abc.ent").unwrap(), Format::Pdb);
}

#[test]
fn multi_chain_labels_carry_chain() {
    let text = fixture("mini.pdb");
    let all = distances_csv(&parse_structure(&text, Format::Pdb, None).unwrap(), 0);
    let a_only = distances_csv(
        &parse_structure(&text, Format::Pdb, Some(&["A".to_string()])).unwrap(),
        0,
    );
    let row = |csv: &str| csv.lines().nth(1).unwrap().to_string();
    assert!(row(&all).contains(",A:"), "{}", row(&all));
    assert!(!row(&a_only).contains(':'), "{}", row(&a_only));
    assert!(!all.contains('\r'));
}
