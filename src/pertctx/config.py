"""Project configuration, loaded from YAML.

Load order (later files override earlier ones, key by key):
  1. the main config file (default: configs/default.yaml in the repo)
  2. local.yaml in the same folder, if it exists (machine-specific, not in Git)

Relative paths are resolved relative to the YAML file that sets them.
Unknown keys raise an error, so a typo cannot be silently ignored.
"""

from __future__ import annotations

from dataclasses import dataclass, fields
from pathlib import Path
from typing import Any

import yaml

# src/pertctx/config.py -> repo root. Valid for a repo checkout (editable install).
REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO_ROOT / "configs" / "default.yaml"
LOCAL_CONFIG_NAME = "local.yaml"


@dataclass(frozen=True)
class Paths:
    data_dir: Path
    results_dir: Path


@dataclass(frozen=True)
class Config:
    paths: Paths
    seed: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "paths": {f.name: str(getattr(self.paths, f.name)) for f in fields(Paths)},
            "seed": self.seed,
        }


def _read_yaml(path: Path) -> dict[str, Any]:
    """Read one YAML file and resolve its relative paths against its own folder."""
    with open(path) as fh:
        data = yaml.safe_load(fh) or {}
    if not isinstance(data, dict):
        raise ValueError(f"{path}: top level must be a mapping of keys to values")

    paths = data.get("paths")
    if paths is not None:
        if not isinstance(paths, dict):
            raise ValueError(f"{path}: 'paths' must be a mapping")
        for key, value in paths.items():
            p = Path(str(value)).expanduser()
            paths[key] = p if p.is_absolute() else (path.parent / p).resolve()
    return data


def _merge(base: dict[str, Any], override: dict[str, Any]) -> dict[str, Any]:
    """Recursively merge two dicts; values in `override` win."""
    merged = dict(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _merge(merged[key], value)
        else:
            merged[key] = value
    return merged


def _check_keys(section: str, data: dict[str, Any], allowed: set[str]) -> None:
    unknown = set(data) - allowed
    missing = allowed - set(data)
    if unknown:
        raise ValueError(f"unknown key(s) in {section}: {sorted(unknown)}")
    if missing:
        raise ValueError(f"missing key(s) in {section}: {sorted(missing)}")


def load_config(path: str | Path | None = None) -> Config:
    """Load the main config file, then apply local.yaml next to it if present."""
    main = Path(path).resolve() if path is not None else DEFAULT_CONFIG
    data = _read_yaml(main)

    local = main.parent / LOCAL_CONFIG_NAME
    if local.exists() and local != main:
        data = _merge(data, _read_yaml(local))

    _check_keys("config", data, {f.name for f in fields(Config)})
    _check_keys("paths", data["paths"], {f.name for f in fields(Paths)})

    seed = data["seed"]
    if not isinstance(seed, int) or isinstance(seed, bool) or seed < 0:
        raise ValueError(f"seed must be a non-negative integer, got {seed!r}")

    return Config(paths=Paths(**data["paths"]), seed=seed)
