//! EvoGuide analysis engine.
//!
//! Pure-Rust ports of the `evoguide` Python CLI analyses, built natively for tests
//! and benchmarks and as WebAssembly (via `evoguide-wasm`) for the browser app.

pub mod coevo;
pub mod fasta;
pub mod gremlin;
pub mod groupsim;
pub mod msa;
pub mod pairs;
pub mod stats;
pub mod structure;
pub mod table;

#[derive(Debug, Clone, PartialEq)]
pub enum Error {
    /// Malformed or inconsistent input.
    Input(String),
    /// Input exceeds a configured size limit.
    TooLarge(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Input(m) | Error::TooLarge(m) => f.write_str(m),
        }
    }
}

impl std::error::Error for Error {}
