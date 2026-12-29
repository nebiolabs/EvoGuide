"""The evoguide-groupsim and evoguide-coevo commands, run in-process."""

import json
import sys

import pytest

import evoguide
from evoguide._provenance import config_options
from evoguide.groupsim import pipeline as groupsim

from .conftest import EXAMPLES

CBM9 = EXAMPLES / "alignments" / "groupsim" / "cbm9.ali"
CBM9_GROUPS = EXAMPLES / "alignments" / "groupsim" / "cbm9_groups.csv"


def run(monkeypatch, prog, main, *args):
    """Run ``main()`` as ``prog args...``; returns the exit code (0 if it returned)."""
    monkeypatch.setattr(sys, "argv", [prog, *map(str, args)])
    try:
        main()
    except SystemExit as e:
        return e.code
    return 0


def files(folder):
    return sorted(p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file())


# ---------------------------------------------------------------- GroupSim


def test_groupsim_version(monkeypatch, capsys):
    assert run(monkeypatch, "evoguide-groupsim", groupsim.main, "--version") == 0
    assert capsys.readouterr().out.strip() == f"evoguide-groupsim {evoguide.__version__}"


def test_groupsim_help(monkeypatch, capsys):
    assert run(monkeypatch, "evoguide-groupsim", groupsim.main, "--help") == 0
    assert "--groups-file" in capsys.readouterr().out


def test_groupsim_unknown_option_is_an_error(monkeypatch, capsys):
    code = run(
        monkeypatch,
        "evoguide-groupsim",
        groupsim.main,
        CBM9,
        "--groups-file",
        CBM9_GROUPS,
        "--no-such-option",
    )
    assert code == 2
    assert "--no-such-option" in capsys.readouterr().err


def test_groupsim_missing_input_is_reported_without_traceback(monkeypatch, capsys, tmp_path):
    code = run(
        monkeypatch,
        "evoguide-groupsim",
        groupsim.main,
        tmp_path / "missing.fasta",
        "--groups-file",
        CBM9_GROUPS,
        "--outdir",
        tmp_path / "out",
    )
    assert code == 1
    err = capsys.readouterr().err
    assert err.startswith("ERROR: FASTA file not found") and "Traceback" not in err


def test_groupsim_reproduces_the_example_report(monkeypatch, tmp_path):
    """Same options as examples/rebuild_examples.sh; every file must match byte for byte."""
    out = tmp_path / "groupsim_cbm9"
    code = run(
        monkeypatch, "evoguide-groupsim", groupsim.main, CBM9,
        "--outdir", out,
        "--groups-file", CBM9_GROUPS,
        "--skip-2d",
        "--lowercase", "auto",
        "--group-gap-cutoff", "0.5",
        "--column-gap-cutoff", "0.3",
        "--cons-win-len", "3",
        "--lamb", "0.7",
        "--scoring-method", "mod",
        "--similarity-matrix", "default",
    )  # fmt: skip
    assert code == 0
    example = EXAMPLES / "reports" / "groupsim_cbm9"
    assert files(out) == files(example)
    for name in files(example):
        assert (out / name).read_bytes() == (example / name).read_bytes(), name


def test_groupsim_run_parameters_work_as_config(monkeypatch, tmp_path):
    first = tmp_path / "first"
    assert (
        run(
            monkeypatch,
            "evoguide-groupsim",
            groupsim.main,
            CBM9,
            "--groups-file",
            CBM9_GROUPS,
            "--skip-2d",
            "--cons-win-len",
            "2",
            "--no-normalize",
            "--outdir",
            first,
        )
        == 0
    )
    record = json.loads((first / "data" / "run_parameters.json").read_text())
    assert record["tool"] == "evoguide-groupsim"
    assert record["evoguide_version"] == evoguide.__version__
    assert record["inputs"] == {"alignment": "cbm9.ali", "groups_file": "cbm9_groups.csv"}
    assert record["parameters"]["cons_win_len"] == 2
    assert record["parameters"]["no_normalize"] is True

    # --config takes the whole record, or its parameters object alone.
    params_only = tmp_path / "config.json"
    params_only.write_text(json.dumps(record["parameters"]))
    for k, config in enumerate([first / "data" / "run_parameters.json", params_only]):
        again = tmp_path / f"again{k}"
        assert (
            run(
                monkeypatch,
                "evoguide-groupsim",
                groupsim.main,
                CBM9,
                "--config",
                config,
                "--outdir",
                again,
            )
            == 0
        )
        for name in [
            "data/groupsim_1d_scores.csv",
            "groupsim_1d_dashboard.html",
            "navigation.html",
        ]:
            assert (again / name).read_bytes() == (first / name).read_bytes(), name
        rerun = json.loads((again / "data" / "run_parameters.json").read_text())
        assert rerun["parameters"] == record["parameters"]


# ------------------------------------------------------------ Coevolution


@pytest.fixture
def coevo():
    pytest.importorskip("tensorflow")
    from evoguide.coevo import pipeline

    return pipeline


def test_coevo_version(monkeypatch, capsys, coevo):
    assert run(monkeypatch, "evoguide-coevo", coevo.main, "--version") == 0
    assert capsys.readouterr().out.strip() == f"evoguide-coevo {evoguide.__version__}"


def test_coevo_unknown_option_is_an_error(monkeypatch, coevo, tmp_path):
    assert run(monkeypatch, "evoguide-coevo", coevo.main, CBM9, "--no-such-option") == 2


def test_coevo_invalid_value_is_reported(monkeypatch, capsys, coevo, tmp_path):
    code = run(
        monkeypatch,
        "evoguide-coevo",
        coevo.main,
        CBM9,
        "--gap-cutoff",
        "0.95",
        "--outdir",
        tmp_path,
    )
    assert code == 1
    assert "exceeds the maximum" in capsys.readouterr().err


def test_coevo_small_run(monkeypatch, coevo, fixtures, tmp_path):
    out = tmp_path / "coevo"
    code = run(
        monkeypatch, "evoguide-coevo", coevo.main, fixtures / "pairs" / "input.fasta",
        "--outdir", out,
        "--structure", fixtures / "structure" / "mini.pdb",
        "--opt-iter", "5",
        "--generate-pairwise",
        "--couplings", "topk",
        "--couplings-topk", "10",
    )  # fmt: skip
    assert code == 0
    expected = {
        "navigation.html", "coevo_dashboard.html", "network.html", "single_site_dashboard.html",
        "pairs_dashboard.html", "groupsim_builder.html",
        "data/alignment.fasta", "data/alignment_summary.json", "data/alignment_depth.json",
        "data/run_parameters.json", "data/coevolution_contacts.csv", "data/gremlin_couplings.npz",
        "data/structure_distances.csv",
        "data/pairs_pairs_all_nonref.csv", "data/pairs_pairs_position_filtered.csv",
        "data/pairs_pairs_fully_filtered.csv",
    }  # fmt: skip
    assert expected <= set(files(out))
    assert (
        f"EvoGuide {evoguide.__version__} (command line)" in (out / "navigation.html").read_text()
    )

    record = json.loads((out / "data" / "run_parameters.json").read_text())
    assert record["tool"] == "evoguide-coevo"
    assert record["inputs"] == {"alignment": "input.fasta", "structure": "mini.pdb"}
    params = record["parameters"]
    assert list(params) == list(coevo.CONFIG_OPTIONS)
    assert (
        params["opt_iter"] == 5 and params["couplings"] == "topk" and params["couplings_topk"] == 10
    )
    assert params["generate_pairwise"] is True and params["structure_chain"] == "A"

    # The record is a valid --config file and sets every option.
    args = coevo.build_parser().parse_args(["x.fasta"])
    coevo.apply_config(args, config_options(record))
    assert coevo.run_parameters(args) == params


def test_coevo_no_filter_on_ref_exports_every_modeled_column(
    monkeypatch, coevo, fixtures, tmp_path
):
    """--no-filter-on-ref keeps reference-gap columns in the .npz (cli-quirks C13)."""
    np = pytest.importorskip("numpy")
    out = tmp_path / "nofilt"
    code = run(
        monkeypatch, "evoguide-coevo", coevo.main, fixtures / "pairs" / "input.fasta",
        "--outdir", out,
        "--opt-iter", "2",
        "--no-filter-on-ref",
        "--couplings", "none",
    )  # fmt: skip
    assert code == 0

    modeled = json.loads((out / "data" / "alignment_depth.json").read_text())["modeled_columns"]
    with np.load(out / "data" / "gremlin_couplings.npz") as npz:
        assert npz["scores"].shape == (modeled, 20, modeled, 20)
        assert len(npz["msa_pos"]) == modeled
        # The reference gaps among those columns are kept, numbered 0.
        gaps = npz["ref_pos"] == 0
        assert gaps.sum() > 0
        assert (npz["ref_aa"][gaps] == "-").all()
        assert (npz["ref_pos"][~gaps] > 0).all()
