#!/usr/bin/env python3

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

PROJECT_DIR: Path = Path(__file__).resolve().parents[1]
EXAMPLES_DIR: Path = PROJECT_DIR / "examples"
EXAMPLE_FILES: list[Path] = sorted(EXAMPLES_DIR.glob("*.py"))


@pytest.mark.parametrize("example", EXAMPLE_FILES, ids=lambda path: path.name)
def test_example(example: Path, tmp_path: Path) -> None:
    """Test whether all the examples run until complete.

    Parameters
    ----------
    example : Path
        Path to example script
    tmp_path : Path
        Temporary path, provided by pytest
    """
    shutil.copy(EXAMPLES_DIR / "config.yaml", tmp_path / "config.yaml")

    environment: dict[str, str] = os.environ.copy()
    environment["PYTHONPATH"] = str(PROJECT_DIR)

    result = subprocess.run(
        [sys.executable, str(example)],
        cwd=tmp_path,
        env=environment,
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, (
        f"{example.name} failed\n\nSTDOUT:\n{result.stdout}\n\nSTDERR:\n{result.stderr}"
    )
