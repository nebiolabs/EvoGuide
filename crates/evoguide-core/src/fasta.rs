//! FASTA alignment parsing.
//!
//! Same rules as the CLI's shared parser (`evoguide.fasta`): blank lines are
//! ignored, whitespace inside sequence lines is removed, and duplicate headers or
//! ragged sequences are errors. [`Alignment::encode`] mirrors `str2int`: characters
//! are kept as written (no upper-casing) and anything outside
//! `ARNDCQEGHILKMFPSTWYV` encodes as a gap, exactly like the TensorFlow CLI.

use crate::Error;

/// Amino-acid alphabet; the gap state is index 20 (last).
pub const ALPHABET: &[u8; 21] = b"ARNDCQEGHILKMFPSTWYV-";
/// Number of residue states (gap excluded).
pub const A: usize = 20;
/// Encoded gap / unknown state.
pub const GAP: u8 = 20;

const fn build_encode_table() -> [u8; 256] {
    let mut table = [GAP; 256];
    let mut k = 0;
    while k < 20 {
        table[ALPHABET[k] as usize] = k as u8;
        k += 1;
    }
    table
}

/// Byte -> state lookup (unknown bytes map to [`GAP`]).
pub static ENCODE: [u8; 256] = build_encode_table();

/// A parsed, equal-length alignment.
#[derive(Debug, Clone)]
pub struct Alignment {
    pub headers: Vec<String>,
    /// Number of sequences.
    pub n: usize,
    /// Number of aligned columns.
    pub ncol: usize,
    /// Raw sequence bytes, row-major `n * ncol`.
    pub raw: Vec<u8>,
}

impl Alignment {
    pub fn row(&self, n: usize) -> &[u8] {
        &self.raw[n * self.ncol..(n + 1) * self.ncol]
    }

    /// Encoded states, row-major `n * ncol`.
    pub fn encode(&self) -> Vec<u8> {
        self.raw.iter().map(|&b| ENCODE[b as usize]).collect()
    }

    pub fn sequence_string(&self, n: usize) -> String {
        String::from_utf8_lossy(self.row(n)).into_owned()
    }

    pub fn index_of(&self, header: &str) -> Option<usize> {
        self.headers.iter().position(|h| h == header)
    }
}

/// Parse FASTA bytes. Blank lines are ignored; whitespace inside sequence lines is
/// removed. Headers must be unique, and all sequences must have the same non-zero
/// length.
pub fn parse_fasta(bytes: &[u8]) -> Result<Alignment, Error> {
    let mut headers: Vec<String> = Vec::new();
    let mut raw: Vec<u8> = Vec::with_capacity(bytes.len());
    let mut ncol: Option<usize> = None;
    let mut current_len = 0usize;

    let finish = |current_len: usize, ncol: &mut Option<usize>, nseq: usize| -> Result<(), Error> {
        match *ncol {
            None => {
                if current_len == 0 {
                    return Err(Error::Input(format!("sequence {nseq} is empty")));
                }
                *ncol = Some(current_len);
            }
            Some(width) if width != current_len => {
                return Err(Error::Input(format!(
                    "all aligned sequences must have the same length: sequence {nseq} has {current_len} columns, expected {width}"
                )));
            }
            _ => {}
        }
        Ok(())
    };

    for (line_no, line) in bytes.split(|&b| b == b'\n').enumerate() {
        let line = trim_ascii(line);
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if !headers.is_empty() {
                finish(current_len, &mut ncol, headers.len())?;
            }
            headers.push(String::from_utf8_lossy(trim_ascii(&line[1..])).into_owned());
            current_len = 0;
        } else {
            if headers.is_empty() {
                return Err(Error::Input(format!(
                    "sequence data appears before a FASTA header on line {}",
                    line_no + 1
                )));
            }
            for &b in line {
                if !b.is_ascii_whitespace() {
                    raw.push(b);
                    current_len += 1;
                }
            }
        }
    }
    if headers.is_empty() {
        return Err(Error::Input(
            "the FASTA file does not contain any sequences".into(),
        ));
    }
    finish(current_len, &mut ncol, headers.len())?;
    let mut seen: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
    for (k, h) in headers.iter().enumerate() {
        if let Some(first) = seen.insert(h.as_str(), k + 1) {
            return Err(Error::Input(format!(
                "duplicate FASTA header '{h}' (sequences {first} and {}); every sequence needs a unique name",
                k + 1
            )));
        }
    }
    let ncol = ncol.unwrap();
    let n = headers.len();
    debug_assert_eq!(raw.len(), n * ncol);
    Ok(Alignment {
        headers,
        n,
        ncol,
        raw,
    })
}

fn trim_ascii(mut s: &[u8]) -> &[u8] {
    while let [first, rest @ ..] = s {
        if first.is_ascii_whitespace() {
            s = rest;
        } else {
            break;
        }
    }
    while let [rest @ .., last] = s {
        if last.is_ascii_whitespace() {
            s = rest;
        } else {
            break;
        }
    }
    s
}

/// Map 0-based MSA columns to reference labels like `"V59"` (1-based residue
/// number), or `None` where the reference has a `-`.
pub fn reference_labels(reference_row: &[u8]) -> Vec<Option<String>> {
    let mut pos = 0usize;
    reference_row
        .iter()
        .map(|&c| {
            if c == b'-' {
                None
            } else {
                pos += 1;
                Some(format!("{}{}", c as char, pos))
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_multiline_and_blank_lines() {
        let aln = parse_fasta(b">a desc\nAC-D\nEF\n\n>b\r\nACDDEF\r\n").unwrap();
        assert_eq!(aln.headers, vec!["a desc", "b"]);
        assert_eq!(aln.ncol, 6);
        assert_eq!(aln.row(0), b"AC-DEF");
        assert_eq!(aln.encode()[..6], [0, 4, 20, 3, 6, 13]);
    }

    #[test]
    fn rejects_duplicate_headers() {
        let err = parse_fasta(b">a\nACD\n>b\nACD\n>a\nACD\n").unwrap_err();
        assert!(err.to_string().contains("duplicate FASTA header 'a' (sequences 1 and 3)"));
    }

    #[test]
    fn rejects_ragged() {
        assert!(parse_fasta(b">a\nACD\n>b\nAC\n").is_err());
    }

    #[test]
    fn lowercase_and_unknown_encode_as_gap() {
        let aln = parse_fasta(b">a\naXB\n").unwrap();
        assert_eq!(aln.encode(), vec![GAP, GAP, GAP]);
    }
}
