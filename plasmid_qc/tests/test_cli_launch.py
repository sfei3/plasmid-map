from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path


def test_module_cli_launches_from_workspace_root():
    repo_root = Path(__file__).resolve().parents[2]
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)

    result = subprocess.run(
        [sys.executable, "-m", "plasmid_qc.cli", "--check-install"],
        cwd=repo_root,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    assert "Python version:" in result.stdout
