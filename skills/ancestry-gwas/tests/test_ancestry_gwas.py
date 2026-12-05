"""Tests for the ancestry-gwas skill.

Run from the repository root after ./setup.sh:
    PATH="$PWD/tools/gwas-env/bin:$PATH" .venv/bin/python -m pytest skills/ancestry-gwas/tests -v

The demo runs once per session (about 30 s) and is shared by the tests that need it.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
ROOT = SKILL_DIR.parents[1]
SCRIPT = SKILL_DIR / "ancestry_gwas.py"
DEMO_DATA = ROOT / "ancestry_pcs" / "example_data"
COMMITTED = ROOT / "results" / "ancestry_pcs" / "checksums.sha256"
DISCLAIMER_START = "ClawBio is a research and educational tool"


def run_skill(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True, cwd=ROOT)


@pytest.fixture(scope="session")
def demo(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("demo") / "out"
    res = run_skill("--demo", "--output", str(out))
    assert res.returncode == 0, f"demo failed\n{res.stdout}\n{res.stderr}"
    return out


def sha256(path: Path) -> str:
    import hashlib
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------- template tests

def test_demo_runs_without_error(demo):
    assert (demo / "report.md").stat().st_size > 0


def test_output_structure(demo):
    """Every file in SKILL.md's Output Structure tree exists (unless marked optional)."""
    tree = (SKILL_DIR / "SKILL.md").read_text().split("## Output Structure")[1].split("```")[1]
    stack: list[str] = []
    expected = []
    for line in tree.splitlines()[2:]:
        m = re.match(r"^([│ ]*)[├└]── (\S+)", line)
        if not m:
            continue
        depth = len(m.group(1)) // 4
        name = m.group(2)
        stack = stack[:depth] + [name.rstrip("/")]
        if "(optional" not in line and not name.endswith("/"):
            expected.append("/".join(stack))
        elif name.endswith("/") and "(optional" not in line:
            expected.append("/".join(stack))
    assert expected, "could not parse the Output Structure tree"
    missing = [p for p in expected if not (demo / p).exists()]
    assert not missing, f"missing outputs: {missing}"


def test_report_contains_disclaimer(demo):
    assert DISCLAIMER_START in (demo / "report.md").read_text()


def test_rejects_malformed_input(tmp_path):
    bad = tmp_path / "pheno.txt"
    bad.write_text("FID IID HEIGHT\n0 a 1.0\n")
    res = run_skill("--bfile", str(DEMO_DATA / "cohort"), "--pheno", str(bad), "--trait", "Y",
                    "--output", str(tmp_path / "out"))
    assert res.returncode == 2
    assert "lacks column" in res.stderr
    assert "Traceback" not in res.stderr


def test_empty_input_handled(tmp_path):
    empty = tmp_path / "pheno.txt"
    empty.write_text("")
    res = run_skill("--bfile", str(DEMO_DATA / "cohort"), "--pheno", str(empty), "--output", str(tmp_path / "o"))
    assert res.returncode == 2
    assert "empty" in res.stderr
    assert "Traceback" not in res.stderr


def test_missing_genotypes_handled(tmp_path):
    res = run_skill("--bfile", str(tmp_path / "nope"), "--pheno", str(DEMO_DATA / "pheno.txt"),
                    "--output", str(tmp_path / "o"))
    assert res.returncode == 2
    assert "not found" in res.stderr
    assert "Traceback" not in res.stderr


# ---------------------------------------------------------------- did it work?

def test_demo_matches_committed_results_byte_for_byte(demo):
    """Reproducibility: the skill reproduces the committed results/ancestry_pcs exactly."""
    committed = {line.split("  ", 1)[1]: line.split("  ", 1)[0]
                 for line in COMMITTED.read_text().splitlines() if line}
    pairs = {
        "gwas_PC/tables/gwas_results.tsv": "compare/regenie_PC/tables/gwas_results.tsv",
        "gwas_noPC/tables/gwas_results.tsv": "compare/regenie_noPC/tables/gwas_results.tsv",
        "pcs/pcs_covar.txt": "pcs/pcs_covar.txt",
        "pcs/eigenval.tsv": "pcs/eigenval.tsv",
        "pcs/related_removed.txt": "pcs/related_removed.txt",
    }
    diffs = [ours for ours, theirs in pairs.items() if sha256(demo / ours) != committed[theirs]]
    assert not diffs, f"not byte-identical to committed results: {diffs}"


def test_demo_controls_confounding(demo):
    """Against the simulation's known truth: PCs remove every false hit; without them some remain."""
    s = json.loads((demo / "result.json").read_text())["summary"]
    assert s["false_positives_bonferroni_with_pcs"] == 0
    assert s["false_positives_bonferroni_without_pcs"] >= 1
    assert 0.95 <= s["lambda_gc_with_pcs"] <= 1.05
    assert s["n_related_pairs"] == 40  # exactly the 40 simulated sibling pairs


def test_reproducibility_bundle(demo):
    repro = demo / "reproducibility"
    for f in ("commands.sh", "pipeline_commands.sh", "environment.yml", "checksums.sha256"):
        assert (repro / f).is_file(), f
    for line in (repro / "checksums.sha256").read_text().splitlines():
        digest, rel = line.split("  ", 1)
        assert sha256(demo / rel) == digest, rel
    assert "$CLAWBIO_ROOT/skills/ancestry-gwas/ancestry_gwas.py" in (repro / "commands.sh").read_text()


def test_published_relatives_validation_is_current():
    """The committed 1000 Genomes validation still shows the published totals (15 pairs, 14 removed)."""
    md = (SKILL_DIR / "validation" / "validation_1000g_relatives.md").read_text()
    assert "| Related pairs closer than first cousins | 15 | 15 | ✅ |" in md
    assert "| Individuals removed | 14 | 14 | ✅ |" in md
