import subprocess
import sys
from pathlib import Path

import pytest

import pertctx
from pertctx.cli import main


def test_version_is_set():
    assert pertctx.__version__ == "0.0.1"


def test_cli_version_flag(capsys):
    with pytest.raises(SystemExit) as exc:
        main(["--version"])
    assert exc.value.code == 0
    assert capsys.readouterr().out.strip() == "pertctx 0.0.1"


def test_cli_no_args_prints_help(capsys):
    assert main([]) == 0
    assert "usage: pertctx" in capsys.readouterr().out


def test_console_script_installed():
    """The `pertctx` command exists on PATH after `pip install -e .`."""
    script = Path(sys.executable).parent / "pertctx"
    assert script.exists(), f"console script not found at {script}"
    result = subprocess.run([str(script), "--version"], capture_output=True, text=True)
    assert result.returncode == 0
    assert "pertctx 0.0.1" in result.stdout
