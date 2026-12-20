"""Named streams use a stable, explicit mapping independent of execution order."""
from __future__ import annotations

import hashlib
import numbers

import numpy as np


def stream(seed: int, *names: str) -> np.random.Generator:
    """PCG64, seeded separately for each ordered sequence of labels."""
    if isinstance(seed, bool) or not isinstance(seed, numbers.Integral) or seed < 0:
        raise ValueError("seed must be a non-negative integer")
    key = []
    for part in names:
        if not isinstance(part, str):
            raise TypeError("stream labels must be strings")
        digest = hashlib.sha256(part.encode("utf8")).digest()[:16]
        key.extend(int.from_bytes(digest[i:i+4], "little") for i in range(0, 16, 4))
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence(int(seed), spawn_key=tuple(key))))
