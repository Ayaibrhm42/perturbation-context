"""Seed every random number generator we use, for reproducible runs."""

import random

import numpy as np


def set_seed(seed: int) -> None:
    """Seed Python, NumPy and PyTorch (CPU, Apple GPU and CUDA).

    Note: some GPU operations are not bit-for-bit deterministic even with a
    fixed seed; results should match closely but may differ in the last digits.
    """
    random.seed(seed)
    np.random.seed(seed)

    import torch  # imported here so non-PyTorch code does not pay the import cost

    torch.manual_seed(seed)  # also seeds MPS and all CUDA devices
