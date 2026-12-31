"""
The DAG must resolve for every shipped config, for the targets a user actually
asks for. CI's `dag` job requests `all`, and `all` does not name `publish`
(#12), so a rule reachable only by naming it was never exercised: `publish`
raised a WildcardError for a multi-locus config and a NameError for the
`{locus}` in `auspice`'s shell command. A dry run is cheap and catches both.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

WORKFLOW = Path(__file__).resolve().parents[1] / "src" / "wildphylo" / "workflow" / "Snakefile"

pytestmark = pytest.mark.skipif(
    shutil.which("snakemake") is None,
    reason="snakemake is not on PATH",
)


def _dry_run(repo_root: Path, config_name: str, target: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [
            sys.executable,
            "-m",
            "snakemake",
            "-s",
            str(WORKFLOW),
            "--configfile",
            str(repo_root / "config" / "pathogen" / config_name),
            "-n",
            target,
        ],
        cwd=repo_root,
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.mark.slow
@pytest.mark.parametrize("config_name", ["cdv-smoke.yaml", "btv.yaml"])
@pytest.mark.parametrize("target", ["all", "publish"])
def test_dag_resolves(repo_root: Path, config_name: str, target: str) -> None:
    r = _dry_run(repo_root, config_name, target)
    out = r.stdout + r.stderr
    assert "WildcardError" not in out, out[-2000:]
    assert "NameError" not in out, out[-2000:]
    assert r.returncode == 0, out[-2000:]


@pytest.mark.slow
def test_dry_run_builds_the_dag_with_no_iqtree_on_path(
    repo_root: Path, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """The missing-binary error comes when ml_tree runs, not when the Snakefile is parsed."""
    monkeypatch.setenv("PATH", str(tmp_path))  # an empty directory: no IQ-TREE name resolves
    r = _dry_run(repo_root, "cdv-smoke.yaml", "all")
    out = r.stdout + r.stderr
    assert r.returncode == 0, out[-2000:]
    assert "tree.binary" not in out, out[-2000:]
