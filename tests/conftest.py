"""Shared test settings.

Tests build small pseudobulk files of their own, which have no entry in the
project's depth-factor table, so they read counts unscaled. The depth scale
itself is tested in tests/test_depth.py.
"""

import pytest


@pytest.fixture(autouse=True)
def _raw_ruler(monkeypatch):
    monkeypatch.setenv("PERTCTX_RULER", "raw")
