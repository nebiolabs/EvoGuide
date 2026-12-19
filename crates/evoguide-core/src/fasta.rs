//! Aligned FASTA parsing.
//!
//! Same rules as the CLI's shared parser (`evoguide.fasta`): blank lines are
//! ignored, whitespace inside sequence lines is removed, and duplicate headers or
//! ragged sequences are errors.
//!
//! Lower-case letters mean different things depending on where an alignment came
//! from, so what happens to them is a choice ([`Lowercase`]): in A3M/A2M files they
//! mark insertions relative to the query and are removed, while in plain aligned
//! FASTA they are ordinary residues and are upper-cased. [`Lowercase::Auto`] works
//! it out from the file and falls back to `Residue` with a warning.
//!
//! Sequences are stored upper-cased with `.` turned into `-`. [`Alignment::encode`]
//! mirrors `str2int`: anything outside `ARNDCQEGHILKMFPSTWYV` encodes as a gap.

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

/// What to do with lower-case letters and `.`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Lowercase {
    /// Decide from the file; fall back to [`Lowercase::Residue`] with a warning.
    Auto,
    /// Insertion markers (A3M/A2M): remove them.
    Insert,
    /// Ordinary residues: upper-case them (`.` becomes a gap).
    Residue,
}

impl Lowercase {
    /// The setting's name, as `from_name` reads it.
    pub fn name(self) -> &'static str {
        match self {
            Lowercase::Auto => "auto",
            Lowercase::Insert => "insert",
            Lowercase::Residue => "residue",
        }
    }

    /// Parse `"auto"`, `"insert"` or `"residue"`.
    pub fn from_name(name: &str) -> Result<Lowercase, Error> {
        match name.trim().to_ascii_lowercase().as_str() {
            "auto" => Ok(Lowercase::Auto),
            "insert" => Ok(Lowercase::Insert),
            "residue" => Ok(Lowercase::Residue),
            other => Err(Error::Input(format!(
                "lowercase must be auto, insert or residue, not '{other}'"
            ))),
        }
    }
}

/// How an alignment was read, for showing to the user.
#[derive(Debug, Clone, Default)]
pub struct AlignmentReport {
    pub n_sequences: usize,
    pub n_columns: usize,
    /// `"insert"` or `"residue"`.
    pub policy: &'static str,
    /// The `lowercase` setting asked for: `"auto"`, `"insert"` or `"residue"`.
    pub requested: &'static str,
    /// `"plain"`, `"a3m"` or `"a2m"`.
    pub format: &'static str,
    /// Why, in a few words.
    pub reason: &'static str,
    /// `Auto` fell back to `Residue` without evidence.
    pub guessed: bool,
    pub lowercase_chars: usize,
    pub dot_chars: usize,
    /// Insert columns removed (A2M).
    pub removed_columns: usize,
    /// Insert characters removed.
    pub removed_chars: usize,
    /// Characters outside `ARNDCQEGHILKMFPSTWYV-`, which analyses treat as gaps.
    pub nonstandard: Vec<(u8, usize)>,
    pub warnings: Vec<String>,
}

impl AlignmentReport {
    pub fn nonstandard_total(&self) -> usize {
        self.nonstandard.iter().map(|&(_, n)| n).sum()
    }

    /// Lines describing what was read (same wording as the CLI).
    pub fn summary(&self) -> String {
        let mut lines: Vec<String> = Vec::new();
        match self.format {
            "a3m" => lines.push(format!(
                "Detected A3M ({}): removed {} lower-case insertion characters.",
                self.reason,
                group_digits(self.removed_chars)
            )),
            "a2m" => lines.push(format!(
                "Detected A2M ({}): removed {} insert column(s) ({} characters).",
                self.reason,
                group_digits(self.removed_columns),
                group_digits(self.removed_chars)
            )),
            _ if self.lowercase_chars > 0 => lines.push(format!(
                "Treated {} lower-case letters as residues (upper-cased).",
                group_digits(self.lowercase_chars)
            )),
            _ => {}
        }
        lines.push(format!(
            "Alignment: {} sequences x {} columns.",
            group_digits(self.n_sequences),
            group_digits(self.n_columns)
        ));
        if !self.nonstandard.is_empty() {
            let mut top = self.nonstandard.clone();
            top.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
            let shown: Vec<String> = top
                .iter()
                .take(5)
                .map(|&(c, n)| format!("{}: {}", c as char, group_digits(n)))
                .collect();
            lines.push(format!(
                "{} non-standard character(s) will be treated as gaps ({}).",
                group_digits(self.nonstandard_total()),
                shown.join(", ")
            ));
        }
        lines.join("\n")
    }

    /// The report as JSON, for the app and `data/alignment_summary.json`.
    pub fn to_json(&self) -> String {
        use crate::table::json_str;
        let ns: Vec<String> = {
            let mut v = self.nonstandard.clone();
            v.sort_by_key(|&(c, _)| c);
            v.iter()
                .map(|&(c, n)| format!("{}:{}", json_str(&(c as char).to_string()), n))
                .collect()
        };
        let warnings: Vec<String> = self.warnings.iter().map(|w| json_str(w)).collect();
        format!(
            "{{\"n_sequences\":{},\"n_columns\":{},\"policy\":{},\"requested\":{},\"format\":{},\"reason\":{},\
             \"guessed\":{},\"lowercase_chars\":{},\"dot_chars\":{},\"removed_columns\":{},\
             \"removed_chars\":{},\"nonstandard\":{{{}}},\"warnings\":[{}],\"summary\":{}}}",
            self.n_sequences,
            self.n_columns,
            json_str(self.policy),
            json_str(self.requested),
            json_str(self.format),
            json_str(self.reason),
            self.guessed,
            self.lowercase_chars,
            self.dot_chars,
            self.removed_columns,
            self.removed_chars,
            ns.join(","),
            warnings.join(","),
            json_str(&self.summary())
        )
    }
}

fn group_digits(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (k, c) in s.chars().enumerate() {
        if k > 0 && (s.len() - k).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// A parsed, equal-length alignment. Sequences are upper-case, `.` already `-`.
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

    /// The alignment as FASTA text, one line per sequence.
    pub fn to_fasta(&self) -> String {
        let mut s = String::with_capacity(self.raw.len() + self.n * 32);
        for k in 0..self.n {
            s.push('>');
            s.push_str(&self.headers[k]);
            s.push('\n');
            s.push_str(&String::from_utf8_lossy(self.row(k)));
            s.push('\n');
        }
        s
    }
}

/// Parse FASTA bytes with [`Lowercase::Auto`].
pub fn parse_fasta(bytes: &[u8]) -> Result<Alignment, Error> {
    Ok(parse_alignment(bytes, Lowercase::Auto, None)?.0)
}

/// Parse FASTA bytes and report what was done. `source_name` is used only to spot
/// `.a3m` / `.a2m` extensions.
pub fn parse_alignment(
    bytes: &[u8],
    lowercase: Lowercase,
    source_name: Option<&str>,
) -> Result<(Alignment, AlignmentReport), Error> {
    let (headers, mut rows) = parse_records(bytes)?;
    let mut report = AlignmentReport {
        policy: "residue",
        requested: lowercase.name(),
        format: "plain",
        reason: "",
        ..Default::default()
    };
    for r in &rows {
        report.lowercase_chars += r.iter().filter(|b| b.is_ascii_lowercase()).count();
        report.dot_chars += r.iter().filter(|&&b| b == b'.').count();
    }

    let (policy, format, reason, guessed) =
        choose_policy(&rows, lowercase, source_name, &mut report)?;
    report.policy = policy;
    report.format = format;
    report.reason = reason;
    report.guessed = guessed;

    match format {
        "a3m" => {
            let before: usize = rows.iter().map(|r| r.len()).sum();
            for r in rows.iter_mut() {
                r.retain(|&b| !b.is_ascii_lowercase() && b != b'.');
            }
            report.removed_chars = before - rows.iter().map(|r| r.len()).sum::<usize>();
        }
        "a2m" => {
            let cols = insert_columns(&rows);
            let keep: Vec<usize> = (0..rows[0].len()).filter(|c| !cols.contains(c)).collect();
            for r in rows.iter_mut() {
                *r = keep.iter().map(|&c| r[c]).collect();
            }
            report.removed_columns = cols.len();
            report.removed_chars = cols.len() * rows.len();
        }
        _ => {}
    }

    for r in rows.iter_mut() {
        for b in r.iter_mut() {
            if *b == b'.' {
                *b = b'-';
            } else {
                *b = b.to_ascii_uppercase();
            }
        }
    }

    if format == "a3m" || format == "a2m" {
        if let Some(k) = rows.iter().position(|r| r.is_empty()) {
            return Err(Error::Input(format!(
                "sequence '{}' is empty once insertion characters are removed; this does not \
                 look like {}. Use lowercase=residue to keep lower-case letters as residues.",
                headers[k],
                format.to_uppercase()
            )));
        }
    }

    validate(&headers, &rows)?;
    let ncol = rows[0].len();
    let n = headers.len();
    let mut raw = Vec::with_capacity(n * ncol);
    for r in &rows {
        raw.extend_from_slice(r);
    }

    let mut counts = [0usize; 256];
    for &b in &raw {
        if b != b'-' && ENCODE[b as usize] == GAP {
            counts[b as usize] += 1;
        }
    }
    report.nonstandard = (0..256)
        .filter(|&c| counts[c] > 0)
        .map(|c| (c as u8, counts[c]))
        .collect();
    report.n_sequences = n;
    report.n_columns = ncol;

    if guessed {
        report.warnings.push(format!(
            "{} lower-case letters were found but nothing says whether they mark insertions; \
             treating them as residues (upper-cased). Choose \"insertions\" if this alignment \
             is A3M/A2M-style.",
            group_digits(report.lowercase_chars)
        ));
    }

    Ok((
        Alignment {
            headers,
            n,
            ncol,
            raw,
        },
        report,
    ))
}

/// Decide what lower-case letters mean (see [`Lowercase::Auto`]).
fn detect_policy(
    rows: &[Vec<u8>],
    source_name: Option<&str>,
) -> Result<(&'static str, &'static str, &'static str, bool), Error> {
    let lower = rows
        .iter()
        .any(|r| r.iter().any(|b| b.is_ascii_lowercase()));
    let dots = rows.iter().any(|r| r.contains(&b'.'));
    if !lower && !dots {
        return Ok(("residue", "plain", "no lower-case letters", false));
    }
    if let Some(name) = source_name {
        let lower_name = name.to_ascii_lowercase();
        if lower_name.ends_with(".a3m") {
            return Ok(("insert", "a3m", "file extension", false));
        }
        if lower_name.ends_with(".a2m") {
            return Ok(("insert", "a2m", "file extension", false));
        }
    }
    let ragged = rows.iter().any(|r| r.len() != rows[0].len());
    if ragged {
        let stripped: Vec<usize> = rows
            .iter()
            .map(|r| {
                r.iter()
                    .filter(|&&b| !b.is_ascii_lowercase() && b != b'.')
                    .count()
            })
            .collect();
        if stripped.iter().all(|&l| l == stripped[0]) {
            return Ok(("insert", "a3m", "unequal row lengths", false));
        }
        return Err(Error::Input(
            "sequences have different lengths and do not line up after removing lower-case \
             insertion characters; the alignment may be truncated or not aligned at all"
                .into(),
        ));
    }
    if dots && !insert_columns(rows).is_empty() {
        return Ok(("insert", "a2m", "insert columns", false));
    }
    // Only lower-case letters are ambiguous; `.` with no insert columns is just a
    // gap character, which needs no guess.
    Ok(("residue", "plain", "no insert markers", lower))
}

fn choose_policy(
    rows: &[Vec<u8>],
    requested: Lowercase,
    source_name: Option<&str>,
    report: &mut AlignmentReport,
) -> Result<(&'static str, &'static str, &'static str, bool), Error> {
    match requested {
        Lowercase::Auto => detect_policy(rows, source_name),
        Lowercase::Residue => Ok(("residue", "plain", "requested", false)),
        Lowercase::Insert => {
            if rows.iter().any(|r| r.len() != rows[0].len()) {
                Ok(("insert", "a3m", "requested", false))
            } else if !insert_columns(rows).is_empty() {
                Ok(("insert", "a2m", "requested", false))
            } else {
                if report.lowercase_chars > 0 {
                    report.warnings.push(
                        "\"insertions\" was chosen, but no insert columns were found; the \
                         lower-case letters were upper-cased instead."
                            .into(),
                    );
                }
                Ok(("residue", "plain", "requested, nothing to remove", false))
            }
        }
    }
}

/// Columns holding only lower-case letters and `.` (A2M insert columns).
fn insert_columns(rows: &[Vec<u8>]) -> Vec<usize> {
    if rows.is_empty() {
        return Vec::new();
    }
    let width = rows[0].len();
    if rows.iter().any(|r| r.len() != width) {
        return Vec::new();
    }
    (0..width)
        .filter(|&c| {
            let mut marked = false;
            for r in rows {
                let ch = r[c];
                if ch.is_ascii_lowercase() || ch == b'.' {
                    marked = true;
                } else {
                    return false;
                }
            }
            marked
        })
        .collect()
}

fn parse_records(bytes: &[u8]) -> Result<(Vec<String>, Vec<Vec<u8>>), Error> {
    let mut headers: Vec<String> = Vec::new();
    let mut rows: Vec<Vec<u8>> = Vec::new();

    for (line_no, line) in bytes.split(|&b| b == b'\n').enumerate() {
        let line = trim_ascii(line);
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            headers.push(String::from_utf8_lossy(trim_ascii(&line[1..])).into_owned());
            rows.push(Vec::new());
        } else {
            let Some(current) = rows.last_mut() else {
                return Err(Error::Input(format!(
                    "sequence data appears before a FASTA header on line {}",
                    line_no + 1
                )));
            };
            current.extend(line.iter().copied().filter(|b| !b.is_ascii_whitespace()));
        }
    }
    if headers.is_empty() {
        return Err(Error::Input(
            "the FASTA file does not contain any sequences".into(),
        ));
    }
    Ok((headers, rows))
}

fn validate(headers: &[String], rows: &[Vec<u8>]) -> Result<(), Error> {
    let mut seen: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
    for (k, h) in headers.iter().enumerate() {
        if let Some(first) = seen.insert(h.as_str(), k + 1) {
            return Err(Error::Input(format!(
                "duplicate FASTA header '{h}' (sequences {first} and {}); every sequence needs \
                 a unique name",
                k + 1
            )));
        }
    }
    let width = rows[0].len();
    if width == 0 {
        return Err(Error::Input("sequence 1 is empty".into()));
    }
    for (k, r) in rows.iter().enumerate() {
        if r.len() != width {
            return Err(Error::Input(format!(
                "all aligned sequences must have the same length: sequence {} has {} columns, \
                 expected {width}",
                k + 1,
                r.len()
            )));
        }
    }
    Ok(())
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
/// number), or `None` where the reference has a `-`. Non-standard residues (X, B,
/// …) are numbered like any other residue, so numbering follows the reference
/// protein even where a column cannot be modeled.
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
        assert!(err
            .to_string()
            .contains("duplicate FASTA header 'a' (sequences 1 and 3)"));
    }

    #[test]
    fn rejects_ragged() {
        assert!(parse_fasta(b">a\nACD\n>b\nAC\n").is_err());
    }

    #[test]
    fn unknown_encodes_as_gap_and_is_reported() {
        let (aln, rep) = parse_alignment(b">a\nAXB\n", Lowercase::Auto, None).unwrap();
        assert_eq!(aln.encode(), vec![0, GAP, GAP]);
        assert_eq!(rep.nonstandard_total(), 2);
    }

    #[test]
    fn lowercase_defaults_to_residues_with_a_warning() {
        let (aln, rep) = parse_alignment(b">a\nacd\n>b\nACD\n", Lowercase::Auto, None).unwrap();
        assert_eq!(aln.row(0), b"ACD");
        assert!(rep.guessed && rep.warnings.len() == 1);
        assert_eq!(rep.lowercase_chars, 3);
    }

    #[test]
    fn a3m_inserts_are_removed() {
        // Unequal rows that line up once lower-case letters go.
        let (aln, rep) = parse_alignment(b">q\nMKVL\n>h\nMKkkVL\n", Lowercase::Auto, None).unwrap();
        assert_eq!(aln.ncol, 4);
        assert_eq!(aln.row(1), b"MKVL");
        assert_eq!(rep.format, "a3m");
        assert_eq!(rep.removed_chars, 2);
    }

    #[test]
    fn a2m_insert_columns_are_removed() {
        let (aln, rep) =
            parse_alignment(b">q\nAC..DE\n>s\nACqwDE\n", Lowercase::Auto, None).unwrap();
        assert_eq!(aln.ncol, 4);
        assert_eq!(aln.row(0), b"ACDE");
        assert_eq!(rep.format, "a2m");
        assert_eq!(rep.removed_columns, 2);
    }

    #[test]
    fn dots_outside_insert_columns_are_gaps() {
        // "." used as a gap character, mixed with upper-case: not A2M.
        let (aln, rep) = parse_alignment(b">a\nA.CD\n>b\nAECD\n", Lowercase::Auto, None).unwrap();
        assert_eq!(aln.row(0), b"A-CD");
        assert_eq!(rep.format, "plain");
        assert!(!rep.guessed);
    }

    #[test]
    fn explicit_policies_override_detection() {
        let (aln, _) =
            parse_alignment(b">q\nAC..DE\n>s\nACqwDE\n", Lowercase::Residue, None).unwrap();
        assert_eq!(aln.row(1), b"ACQWDE");
        let (aln, rep) =
            parse_alignment(b">a\nacd\n>b\nACD\n", Lowercase::Insert, None).unwrap();
        assert_eq!(aln.row(0), b"ACD");
        assert_eq!(rep.warnings.len(), 1);
    }

    #[test]
    fn extension_picks_a3m() {
        let (aln, rep) =
            parse_alignment(b">q\nMKVL\n>h\nMKkVL\n", Lowercase::Auto, Some("hits.a3m")).unwrap();
        assert_eq!(rep.reason, "file extension");
        assert_eq!(aln.ncol, 4);
    }
}
