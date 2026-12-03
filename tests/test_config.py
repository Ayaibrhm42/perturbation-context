from pathlib import Path

import numpy as np
import pytest
import torch

from pertctx.cli import main
from pertctx.config import REPO_ROOT, load_config
from pertctx.seed import set_seed


def write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


@pytest.fixture
def cfg_dir(tmp_path: Path) -> Path:
    """A throwaway config folder, so tests never depend on the real local.yaml."""
    write(
        tmp_path / "configs" / "default.yaml",
        "paths:\n  data_dir: ../data\n  results_dir: ../results\nseed: 0\n",
    )
    return tmp_path / "configs"


def test_repo_default_config_loads():
    cfg = load_config(REPO_ROOT / "configs" / "default.yaml")
    assert isinstance(cfg.seed, int)
    assert cfg.paths.data_dir.is_absolute()


def test_relative_paths_resolve_against_yaml_folder(cfg_dir):
    cfg = load_config(cfg_dir / "default.yaml")
    assert cfg.paths.data_dir == (cfg_dir.parent / "data").resolve()
    assert cfg.paths.results_dir == (cfg_dir.parent / "results").resolve()


def test_local_yaml_overrides_only_given_keys(cfg_dir, tmp_path):
    write(cfg_dir / "local.yaml", f"paths:\n  data_dir: {tmp_path / 'ssd'}\n")
    cfg = load_config(cfg_dir / "default.yaml")
    assert cfg.paths.data_dir == tmp_path / "ssd"  # overridden
    assert cfg.paths.results_dir == (cfg_dir.parent / "results").resolve()  # kept
    assert cfg.seed == 0  # kept


def test_home_directory_is_expanded(cfg_dir):
    write(cfg_dir / "local.yaml", "paths:\n  data_dir: ~/pertctx-data\n")
    cfg = load_config(cfg_dir / "default.yaml")
    assert cfg.paths.data_dir == Path.home() / "pertctx-data"


@pytest.mark.parametrize(
    "local_text, message",
    [
        ("sed: 1\n", "unknown key"),  # typo at top level
        ("paths:\n  data_dri: /x\n", "unknown key"),  # typo inside paths
        ("seed: -1\n", "non-negative integer"),
        ("seed: true\n", "non-negative integer"),
        ("seed: '3'\n", "non-negative integer"),
    ],
)
def test_bad_config_is_rejected(cfg_dir, local_text, message):
    write(cfg_dir / "local.yaml", local_text)
    with pytest.raises(ValueError, match=message):
        load_config(cfg_dir / "default.yaml")


def test_missing_key_is_rejected(tmp_path):
    path = write(tmp_path / "c.yaml", "paths:\n  data_dir: d\n  results_dir: r\n")
    with pytest.raises(ValueError, match="missing key"):
        load_config(path)


def test_cli_config_prints_resolved_values(cfg_dir, capsys):
    assert main(["--config", str(cfg_dir / "default.yaml"), "config"]) == 0
    out = capsys.readouterr().out
    assert f"data_dir: {(cfg_dir.parent / 'data').resolve()}" in out
    assert "seed: 0" in out


def test_set_seed_makes_numpy_and_torch_reproducible():
    set_seed(123)
    a_np, a_t = np.random.rand(5), torch.rand(5)
    set_seed(123)
    b_np, b_t = np.random.rand(5), torch.rand(5)
    assert np.array_equal(a_np, b_np)
    assert torch.equal(a_t, b_t)
