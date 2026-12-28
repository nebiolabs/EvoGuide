#!/usr/bin/env bash
# Rebuild the example reports in examples/reports/ from the inputs in examples/.
#
# Usage, from any directory, with the evoguide environment active
# (conda activate evoguide):
#
#   examples/rebuild_examples.sh           rebuild and replace examples/reports/*
#   examples/rebuild_examples.sh --check   rebuild into a temporary folder and
#                                          compare with examples/reports/; changes
#                                          nothing, exits 1 on any difference
#
# Every analysis option is spelled out, so a change to a CLI default does not
# silently change the examples. On one machine the runs are deterministic: the
# same code and inputs give byte-identical files, so --check reports only real
# changes. Another CPU or TensorFlow build may differ in the last digits of the
# coevolution scores.
set -euo pipefail

mode=rebuild
case "${1:-}" in
  "") ;;
  --check) mode=check ;;
  -h | --help) sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
  *) echo "unknown argument: $1 (try --help)" >&2; exit 2 ;;
esac

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"
for tool in evoguide-coevo evoguide-groupsim; do
  if ! command -v "$tool" > /dev/null; then
    echo "$tool not found: activate the evoguide environment (conda activate evoguide)" >&2
    exit 1
  fi
done

work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

echo "== coevo_1XPB_eff09: TEM-1 beta-lactamase alignment and structure"
evoguide-coevo examples/alignments/coevo/BLAT_ECOLX_aln.fasta \
  --outdir "$work/coevo_1XPB_eff09" \
  --structure examples/structures/1XPB.pdb \
  --structure-chain A \
  --structure-min-sep 0 \
  --lowercase auto \
  --gap-cutoff 0.5 \
  --eff-cutoff 0.9 \
  --lam-v 0.01 \
  --lam-w 0.01 \
  --opt-iter 100 \
  --opt-rate 1.0 \
  --min-sep 0 \
  --filter-on-ref \
  --couplings topk \
  --couplings-topk 100

echo "== groupsim_cbm9: CBM9 subfamilies 1 and 2, 1D scores only"
evoguide-groupsim examples/alignments/groupsim/cbm9.ali \
  --outdir "$work/groupsim_cbm9" \
  --groups-file examples/alignments/groupsim/cbm9_groups.csv \
  --skip-2d \
  --lowercase auto \
  --group-gap-cutoff 0.5 \
  --column-gap-cutoff 0.3 \
  --cons-win-len 3 \
  --lamb 0.7 \
  --scoring-method mod \
  --similarity-matrix default

reports=(coevo_1XPB_eff09 groupsim_cbm9)

# data/gremlin_couplings.npz always holds the full (20L)^2 tensor, which is
# about 83 MB for this example: too large to keep in the repository, and this
# one is derived, not an input. It is left out of examples/reports/ and of the
# --check comparison; rerun this script, or the web app, to get it back.
derived=(gremlin_couplings.npz)

if [[ $mode == check ]]; then
  status=0
  for name in "${reports[@]}"; do
    if diff -r -q "${derived[@]/#/-x}" "examples/reports/$name" "$work/$name"; then
      echo "$name: identical"
    else
      status=1
    fi
  done
  exit "$status"
fi

for name in "${reports[@]}"; do
  rm -rf "examples/reports/$name"
  cp -R "$work/$name" "examples/reports/$name"
  for f in "${derived[@]}"; do rm -f "examples/reports/$name/data/$f"; done
done
echo "Rebuilt: ${reports[*]/#/examples/reports/}"
