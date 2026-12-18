//! Native driver for parity checks and benchmarks.
//!
//! evoguide-bench <alignment.fasta> <out_prefix> [--iters N] [--threads T] [--no-w]
//!
//! Writes `<out_prefix>_contacts.csv`, `<out_prefix>_w.npy` (full L×20×L×20 W,
//! comparable to the TF CLI `mrf["w"]`) and `<out_prefix>_meta.json`.

use std::io::Write;
use std::time::Instant;

use evoguide_core::coevo::{self, CoevoOptions};
use evoguide_core::fasta::parse_fasta;
use evoguide_core::gremlin::{self, estimate_bytes, estimate_macs_per_iteration};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("pairs") => return cmd_pairs(&args[2..]),
        Some("distances") => return cmd_distances(&args[2..]),
        _ => {}
    }
    if args.len() < 3 {
        eprintln!("usage: evoguide-bench <alignment.fasta> <out_prefix> [--iters N] [--threads T] [--no-w]");
        std::process::exit(2);
    }
    let mut opts = CoevoOptions::default();
    let mut write_w = true;
    let mut i = 3;
    while i < args.len() {
        match args[i].as_str() {
            "--iters" => {
                opts.gremlin.iterations = args[i + 1].parse().unwrap();
                i += 1;
            }
            "--threads" => {
                let t: usize = args[i + 1].parse().unwrap();
                rayon::ThreadPoolBuilder::new()
                    .num_threads(t)
                    .build_global()
                    .unwrap();
                i += 1;
            }
            "--no-w" => write_w = false,
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }

    let t0 = Instant::now();
    let bytes = std::fs::read(&args[1]).expect("read fasta");
    let aln = parse_fasta(&bytes).expect("parse fasta");
    let t_parse = t0.elapsed().as_secs_f64();

    let t1 = Instant::now();
    let (reference, msa) = coevo::prepare(&aln, &opts).expect("prepare");
    let t_prep = t1.elapsed().as_secs_f64();
    let (n, l) = (msa.n, msa.l);
    eprintln!(
        "N={n} L={l} neff={:.2} threads={} est_mem={:.1} MB, {:.2e} MAC/iter",
        msa.neff,
        rayon::current_num_threads(),
        estimate_bytes(n, l) as f64 / 1e6,
        estimate_macs_per_iteration(n, l) as f64
    );

    let t2 = Instant::now();
    let iters = opts.gremlin.iterations;
    let mrf = gremlin::fit(&msa, &opts.gremlin, &mut |it, loss| {
        if it == 1 || it % 20 == 0 || it == iters {
            eprintln!(
                "iteration {it}: loss = {loss:.2} ({:.1}s)",
                t2.elapsed().as_secs_f64()
            );
        }
        true
    })
    .unwrap();
    let t_fit = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let result = coevo::finish(&aln, reference, msa, mrf, opts.min_sep);
    let t_finish = t3.elapsed().as_secs_f64();

    let prefix = &args[2];
    std::fs::write(
        format!("{prefix}_contacts.csv"),
        coevo::contacts_csv(&result.contacts),
    )
    .unwrap();
    if write_w {
        write_w_npy(&format!("{prefix}_w.npy"), &result.mrf);
        std::fs::write(
            format!("{prefix}_couplings.json"),
            result.couplings.to_json(&result.mrf),
        )
        .unwrap();
        let cols: Vec<String> = result.msa.columns.iter().map(|c| c.to_string()).collect();
        std::fs::write(format!("{prefix}_columns.txt"), cols.join("\n")).unwrap();
    }
    let gmacs = estimate_macs_per_iteration(n, l) as f64 * iters as f64 / t_fit / 1e9;
    let meta = format!(
        "{{\"n\":{n},\"l\":{l},\"threads\":{},\"parse_s\":{t_parse:.3},\"prepare_s\":{t_prep:.3},\"fit_s\":{t_fit:.3},\"finish_s\":{t_finish:.3},\"gmac_per_s\":{gmacs:.2}}}\n",
        rayon::current_num_threads()
    );
    std::fs::write(format!("{prefix}_meta.json"), &meta).unwrap();
    eprint!("{meta}");
}

fn write_w_npy(path: &str, mrf: &evoguide_core::gremlin::Mrf) {
    let l = mrf.l;
    let mut header =
        format!("{{'descr': '<f4', 'fortran_order': False, 'shape': ({l}, 20, {l}, 20), }}");
    let total = 10 + header.len() + 1;
    header.push_str(&" ".repeat((64 - total % 64) % 64));
    header.push('\n');
    let mut f = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    f.write_all(b"\x93NUMPY\x01\x00").unwrap();
    f.write_all(&(header.len() as u16).to_le_bytes()).unwrap();
    f.write_all(header.as_bytes()).unwrap();
    for i in 0..l {
        for a in 0..20 {
            for j in 0..l {
                for b in 0..20 {
                    f.write_all(&mrf.w(i, a, j, b).to_le_bytes()).unwrap();
                }
            }
        }
    }
}

/// evoguide-bench pairs <alignment.fasta> <out_prefix> [gap_cutoff]
fn cmd_pairs(a: &[String]) {
    use evoguide_core::pairs::{pair_tables, PairTable};
    let aln = parse_fasta(&std::fs::read(&a[0]).unwrap()).unwrap();
    let gap: f64 = a.get(2).map(|g| g.parse().unwrap()).unwrap_or(0.5);
    let t0 = Instant::now();
    let t = pair_tables(&aln, gap, 0, true);
    eprintln!(
        "{} pair rows in {:.2}s",
        t.rows.len(),
        t0.elapsed().as_secs_f64()
    );
    for (table, name) in [
        (PairTable::AllNonref, "pairs_all_nonref"),
        (PairTable::PositionFiltered, "pairs_position_filtered"),
        (PairTable::FullyFiltered, "pairs_fully_filtered"),
    ] {
        std::fs::write(format!("{}_{name}.csv", a[1]), t.to_csv(table)).unwrap();
    }
}

/// evoguide-bench distances <structure.pdb|cif> <out.csv> [chain|-] [min_sep]
fn cmd_distances(a: &[String]) {
    use evoguide_core::structure::{distances_csv, parse_structure, Format};
    let text = std::fs::read_to_string(&a[0]).unwrap();
    let chains: Option<Vec<String>> = a
        .get(2)
        .filter(|c| c.as_str() != "-")
        .map(|c| vec![c.clone()]);
    let sep: i64 = a.get(3).map(|s| s.parse().unwrap()).unwrap_or(0);
    let res = parse_structure(&text, Format::from_name(&a[0]).unwrap(), chains.as_deref()).unwrap();
    std::fs::write(&a[1], distances_csv(&res, sep)).unwrap();
    eprintln!("{} residues", res.len());
}
