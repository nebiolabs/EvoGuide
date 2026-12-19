//! Residue distances from a PDB or mmCIF structure (`evoguide.coevo.distances`).
//!
//! Follows the biotite-based CLI: model 1 only; first letter alt-loc per residue;
//! mmCIF author fields; HETATM, solvent (HOH/SOL) and hydrogen atoms removed;
//! standard amino acids only; residues keyed by (chain, residue number, insertion
//! code), so `52` and `52A` stay separate. Coordinates are float32; differences are
//! taken in float32 and squared/summed in float64, as in the CLI.

use crate::Error;

const THREE_TO_ONE: [(&str, u8); 20] = [
    ("ALA", b'A'),
    ("ARG", b'R'),
    ("ASN", b'N'),
    ("ASP", b'D'),
    ("CYS", b'C'),
    ("GLU", b'E'),
    ("GLN", b'Q'),
    ("GLY", b'G'),
    ("HIS", b'H'),
    ("ILE", b'I'),
    ("LEU", b'L'),
    ("LYS", b'K'),
    ("MET", b'M'),
    ("PHE", b'F'),
    ("PRO", b'P'),
    ("SER", b'S'),
    ("THR", b'T'),
    ("TRP", b'W'),
    ("TYR", b'Y'),
    ("VAL", b'V'),
];

fn one_letter(res: &str) -> Option<u8> {
    THREE_TO_ONE
        .iter()
        .find(|(t, _)| *t == res)
        .map(|(_, o)| *o)
}

#[derive(Debug, Clone)]
struct Atom {
    hetero: bool,
    alt: String,
    res_name: String,
    chain: String,
    res_id: i64,
    ins_code: String,
    element: String,
    xyz: [f32; 3],
}

#[derive(Debug, Clone)]
pub struct Residue {
    pub chain: String,
    pub resseq: i64,
    /// PDB insertion code (`A` in `52A`), empty when there is none.
    pub ins_code: String,
    pub resname: u8,
    pub coords: Vec<[f32; 3]>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Pdb,
    Cif,
}

impl Format {
    /// From a file name (`.pdb`/`.ent` or `.cif`/`.mmcif`, as accepted by the CLI).
    pub fn from_name(name: &str) -> Result<Format, Error> {
        let lower = name.to_ascii_lowercase();
        if lower.ends_with(".pdb") || lower.ends_with(".ent") {
            Ok(Format::Pdb)
        } else if lower.ends_with(".cif") || lower.ends_with(".mmcif") {
            Ok(Format::Cif)
        } else {
            Err(Error::Input(format!(
                "Unsupported structure format: {name}. Use a .pdb, .ent, .cif or .mmcif file."
            )))
        }
    }
}

fn col(line: &str, a: usize, b: usize) -> &str {
    let end = b.min(line.len());
    if a >= end {
        ""
    } else {
        line.get(a..end).unwrap_or("")
    }
}

fn parse_pdb(text: &str) -> Result<Vec<Atom>, Error> {
    let mut atoms = Vec::new();
    let mut seen_model = false;
    for line in text.lines() {
        if line.starts_with("MODEL") {
            if seen_model {
                break; // only the first model
            }
            seen_model = true;
            continue;
        }
        if line.starts_with("ENDMDL") && seen_model {
            break;
        }
        let rec = col(line, 0, 6);
        let hetero = rec == "HETATM";
        if !(rec == "ATOM  " || rec.trim_end() == "ATOM" || hetero) {
            continue;
        }
        let num = |a, b| -> Result<f32, Error> {
            col(line, a, b)
                .trim()
                .parse::<f64>()
                .map(|v| v as f32)
                .map_err(|_| Error::Input(format!("bad coordinate in PDB line: {line}")))
        };
        let name = col(line, 12, 16).trim().to_string();
        let mut element = col(line, 76, 78).trim().to_string();
        if element.is_empty() {
            element = name
                .chars()
                .filter(|c| c.is_ascii_alphabetic())
                .take(1)
                .collect();
        }
        atoms.push(Atom {
            hetero,
            alt: col(line, 16, 17).trim().to_string(),
            res_name: col(line, 17, 20).trim().to_string(),
            chain: col(line, 21, 22).trim().to_string(),
            res_id: col(line, 22, 26)
                .trim()
                .parse()
                .map_err(|_| Error::Input(format!("bad residue number in PDB line: {line}")))?,
            ins_code: col(line, 26, 27).trim().to_string(),
            element: element.to_ascii_uppercase(),
            xyz: [num(30, 38)?, num(38, 46)?, num(46, 54)?],
        });
    }
    Ok(atoms)
}

/// Tokenise mmCIF text (whitespace-separated, quoted strings, `;` text fields).
fn cif_tokens(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut lines = text.lines().peekable();
    while let Some(line) = lines.next() {
        if let Some(rest) = line.strip_prefix(';') {
            let mut buf = rest.to_string();
            for l in lines.by_ref() {
                if l.starts_with(';') {
                    break;
                }
                buf.push('\n');
                buf.push_str(l);
            }
            out.push(buf);
            continue;
        }
        let b = line.as_bytes();
        let mut i = 0;
        while i < b.len() {
            if b[i].is_ascii_whitespace() {
                i += 1;
                continue;
            }
            if b[i] == b'#' {
                break;
            }
            if b[i] == b'\'' || b[i] == b'"' {
                let q = b[i];
                let start = i + 1;
                let mut j = start;
                // A quote closes only when followed by whitespace or end of line.
                while j < b.len()
                    && !(b[j] == q && (j + 1 == b.len() || b[j + 1].is_ascii_whitespace()))
                {
                    j += 1;
                }
                out.push(line[start..j.min(b.len())].to_string());
                i = j + 1;
            } else {
                let start = i;
                while i < b.len() && !b[i].is_ascii_whitespace() {
                    i += 1;
                }
                out.push(line[start..i].to_string());
            }
        }
    }
    out
}

fn parse_cif(text: &str) -> Result<Vec<Atom>, Error> {
    let tok = cif_tokens(text);
    let mut i = 0;
    while i < tok.len() {
        if tok[i] == "loop_" && tok.get(i + 1).is_some_and(|t| t.starts_with("_atom_site.")) {
            let mut names = Vec::new();
            i += 1;
            while i < tok.len() && tok[i].starts_with("_atom_site.") {
                names.push(tok[i]["_atom_site.".len()..].to_string());
                i += 1;
            }
            let start = i;
            while i < tok.len()
                && !(tok[i].starts_with('_') || tok[i] == "loop_" || tok[i].starts_with("data_"))
            {
                i += 1;
            }
            let values = &tok[start..i];
            let w = names.len();
            if !values.len().is_multiple_of(w) {
                return Err(Error::Input(
                    "malformed _atom_site loop in mmCIF file".into(),
                ));
            }
            let find = |k: &str| names.iter().position(|n| n == k);
            let pick = |a: &str, b: &str| find(a).or_else(|| find(b));
            let need = |o: Option<usize>, k: &str| {
                o.ok_or_else(|| Error::Input(format!("mmCIF file lacks _atom_site.{k}")))
            };
            let c_group = need(find("group_PDB"), "group_PDB")?;
            let c_elem = need(find("type_symbol"), "type_symbol")?;
            let c_res = need(pick("auth_comp_id", "label_comp_id"), "auth_comp_id")?;
            let c_chain = need(pick("auth_asym_id", "label_asym_id"), "auth_asym_id")?;
            let c_seq = need(pick("auth_seq_id", "label_seq_id"), "auth_seq_id")?;
            let c_x = need(find("Cartn_x"), "Cartn_x")?;
            let c_y = need(find("Cartn_y"), "Cartn_y")?;
            let c_z = need(find("Cartn_z"), "Cartn_z")?;
            let c_alt = find("label_alt_id");
            let c_ins = find("pdbx_PDB_ins_code");
            let c_model = find("pdbx_PDB_model_num");
            let blank = |s: &str| {
                if s == "." || s == "?" {
                    String::new()
                } else {
                    s.to_string()
                }
            };
            let mut atoms = Vec::new();
            let mut first_model: Option<&str> = None;
            for row in values.chunks_exact(w) {
                if let Some(cm) = c_model {
                    let m = row[cm].as_str();
                    match first_model {
                        None => first_model = Some(m),
                        Some(f) if f != m => continue,
                        _ => {}
                    }
                }
                let f = |c: usize| -> Result<f32, Error> {
                    row[c].parse::<f64>().map(|v| v as f32).map_err(|_| {
                        Error::Input(format!("bad coordinate '{}' in mmCIF file", row[c]))
                    })
                };
                atoms.push(Atom {
                    hetero: row[c_group] == "HETATM",
                    alt: c_alt.map(|c| blank(&row[c])).unwrap_or_default(),
                    res_name: row[c_res].clone(),
                    chain: row[c_chain].clone(),
                    res_id: row[c_seq].parse().unwrap_or(i64::MIN),
                    ins_code: c_ins.map(|c| blank(&row[c])).unwrap_or_default(),
                    element: row[c_elem].to_ascii_uppercase(),
                    xyz: [f(c_x)?, f(c_y)?, f(c_z)?],
                });
            }
            return Ok(atoms);
        }
        i += 1;
    }
    Err(Error::Input(
        "no _atom_site loop found in mmCIF file".into(),
    ))
}

/// biotite `filter_first_altloc`: per residue (consecutive atoms with the same
/// chain, number, insertion code and name) keep atoms without an alt-loc or with
/// the first lettered alt-loc in that residue.
fn first_altloc(atoms: Vec<Atom>) -> Vec<Atom> {
    let mut keep = vec![false; atoms.len()];
    let mut start = 0;
    while start < atoms.len() {
        let a0 = &atoms[start];
        let mut stop = start + 1;
        while stop < atoms.len() {
            let a = &atoms[stop];
            if a.chain != a0.chain
                || a.res_id != a0.res_id
                || a.ins_code != a0.ins_code
                || a.res_name != a0.res_name
            {
                break;
            }
            stop += 1;
        }
        let first = atoms[start..stop]
            .iter()
            .find(|a| a.alt.chars().next().is_some_and(|c| c.is_alphabetic()))
            .map(|a| a.alt.clone());
        for k in start..stop {
            let alt = &atoms[k].alt;
            keep[k] = alt.is_empty() || Some(alt) == first.as_ref();
        }
        start = stop;
    }
    atoms
        .into_iter()
        .zip(keep)
        .filter_map(|(a, k)| k.then_some(a))
        .collect()
}

/// Parse a structure into residues with heavy-atom coordinates (`parse_pdb_file`).
pub fn parse_structure(
    text: &str,
    format: Format,
    chains: Option<&[String]>,
) -> Result<Vec<Residue>, Error> {
    let atoms = match format {
        Format::Pdb => parse_pdb(text)?,
        Format::Cif => parse_cif(text)?,
    };
    let atoms = first_altloc(atoms);
    let mut residues: Vec<Residue> = Vec::new();
    let mut index: std::collections::HashMap<(String, i64, String), usize> =
        std::collections::HashMap::new();
    for a in atoms {
        if a.hetero || a.res_name == "HOH" || a.res_name == "SOL" || a.element == "H" {
            continue;
        }
        let Some(code) = one_letter(&a.res_name) else {
            continue;
        };
        if let Some(ch) = chains {
            if !ch.contains(&a.chain) {
                continue;
            }
        }
        let key = (a.chain.clone(), a.res_id, a.ins_code.clone());
        let k = *index.entry(key).or_insert_with(|| {
            residues.push(Residue {
                chain: a.chain.clone(),
                resseq: a.res_id,
                ins_code: a.ins_code.clone(),
                resname: code,
                coords: Vec::new(),
            });
            residues.len() - 1
        });
        residues[k].coords.push(a.xyz);
    }
    residues.sort_by(|a, b| {
        (a.chain.as_str(), a.resseq, a.ins_code.as_str()).cmp(&(
            b.chain.as_str(),
            b.resseq,
            b.ins_code.as_str(),
        ))
    });
    Ok(residues)
}

/// Position of each residue along its chain, for `min_sep` (`chain_positions`).
/// Residues must be sorted as [`parse_structure`] returns them. Each step along a
/// chain adds the gap in residue number, or 1 when the number repeats (an insertion
/// code), so `52, 52A, 52B, 53` sit at 52, 53, 54, 55. Without insertion codes this
/// is the residue number itself.
fn chain_positions(residues: &[Residue]) -> Vec<i64> {
    let mut out: Vec<i64> = Vec::with_capacity(residues.len());
    for (k, r) in residues.iter().enumerate() {
        let pos = match k.checked_sub(1).map(|p| (p, &residues[p])) {
            Some((p, prev)) if prev.chain == r.chain => {
                out[p] + (r.resseq.saturating_sub(prev.resseq)).max(1)
            }
            _ => r.resseq,
        };
        out.push(pos);
    }
    out
}

/// `structure_distances.csv`: minimum heavy-atom distance for residue pairs i < j,
/// keeping same-chain pairs at least `min_sep` apart along the chain (residue
/// numbers, plus one per insertion code). Labels are `V59` (`S52A` with an
/// insertion code), or `A:V59` when the residues span more than one chain.
pub fn distances_csv(residues: &[Residue], min_sep: i64) -> String {
    use rayon::prelude::*;
    let n = residues.len();
    let with_chain = residues.iter().any(|r| r.chain != residues[0].chain);
    let positions = chain_positions(residues);
    let positions = positions.as_slice();
    let label = |r: &Residue| {
        if with_chain {
            format!(
                "{}:{}{}{}",
                r.chain, r.resname as char, r.resseq, r.ins_code
            )
        } else {
            format!("{}{}{}", r.resname as char, r.resseq, r.ins_code)
        }
    };
    let lines: Vec<String> = (0..n)
        .into_par_iter()
        .flat_map_iter(|i| {
            let ri = &residues[i];
            (i + 1..n).filter_map(move |j| {
                let rj = &residues[j];
                // One rule everywhere: keep pairs at least `min_sep` apart.
                if ri.chain == rj.chain && (positions[i] - positions[j]).abs() < min_sep {
                    return None;
                }
                let mut best = f64::INFINITY;
                for p in &ri.coords {
                    for q in &rj.coords {
                        // float32 differences, squared and summed in float64: numpy
                        // promotes `np.float32 ** 2` to float64 in the CLI.
                        let (dx, dy, dz) = (
                            (p[0] - q[0]) as f64,
                            (p[1] - q[1]) as f64,
                            (p[2] - q[2]) as f64,
                        );
                        let d = (dx * dx + dy * dy + dz * dz).sqrt();
                        if d < best {
                            best = d;
                        }
                    }
                }
                Some(format!("{best:.3},{},{}\n", label(ri), label(rj)))
            })
        })
        .collect();
    let mut out = String::from("distance,residue_i,residue_j\n");
    for l in lines {
        out.push_str(&l);
    }
    out
}
