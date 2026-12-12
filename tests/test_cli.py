"""End-to-end run of the command-line entry point, and the CSV writer it uses."""

from __future__ import annotations

import csv
import importlib.util
from pathlib import Path

import pytest

from plinter.cli import main
from plinter.report import write_rows_csv
from plinter.structures import TARGETS

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "pdb"
RESULTS_DIR = ROOT / "results"

# Outputs that depend only on Biopython and this package. The RDKit and PLIP
# tables are left out on purpose: CI installs those unpinned, and a descriptor
# that moves in the second decimal upstream is not a defect here.
REPRODUCIBLE = (
    "summary.json",
    "residue_comparison.csv",
    "validation.csv",
    *(f"contacts_{t.pdb_id.lower()}_{t.ligand}.csv" for t in TARGETS),
)


def test_cli_reproduces_the_committed_results(tmp_path):
    """Every figure quoted in the README is read from ``results/``, so a run on
    the committed structures has to write those files again unchanged."""
    for target in TARGETS:
        if not (DATA_DIR / target.filename).exists():
            pytest.skip(f"{target.filename} missing; run `make data` first")

    argv = ["--data-dir", str(DATA_DIR), "--results-dir", str(tmp_path)]
    if importlib.util.find_spec("rdkit") is None:
        argv.append("--no-chemistry")

    assert main(argv) == 0

    for name in REPRODUCIBLE:
        written = (tmp_path / name).read_text(encoding="utf-8")
        assert written == (RESULTS_DIR / name).read_text(encoding="utf-8"), name

    if importlib.util.find_spec("matplotlib") is not None:
        for figure in ("closest_approach.png", "interaction_profile.png"):
            assert (tmp_path / figure).stat().st_size > 0


def test_rows_with_different_keys_share_one_header(tmp_path):
    """A PLIP profile has a count column only for the classes it found, so the
    second ligand can carry a column the first lacks."""
    rows = [
        {"ligand": "MOT", "n_salt_bridge": 2},
        {"ligand": "LII", "n_halogen_bond": 1},
    ]

    path = write_rows_csv(rows, tmp_path / "rows.csv")

    with path.open(newline="", encoding="utf-8") as handle:
        assert list(csv.DictReader(handle)) == [
            {"ligand": "MOT", "n_salt_bridge": "2", "n_halogen_bond": ""},
            {"ligand": "LII", "n_salt_bridge": "", "n_halogen_bond": "1"},
        ]
