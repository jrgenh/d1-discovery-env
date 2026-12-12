"""Counter-based hashing, so any property of any founder haplotype can be recomputed on demand."""
from __future__ import annotations

import math

MASK = (1 << 64) - 1


def _mix(x: int) -> int:
    x = (x + 0x9E3779B97F4A7C15) & MASK
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK
    return x ^ (x >> 31)


def h(*keys: int) -> int:
    x = 0x5DEECE66D
    for k in keys:
        x = _mix(x ^ (k & MASK))
    return x


def u(*keys: int) -> float:
    return (h(*keys) >> 11) / float(1 << 53)


def normal(*keys: int) -> float:
    a = max(u(*keys, 1), 1e-12)
    b = u(*keys, 2)
    return math.sqrt(-2 * math.log(a)) * math.cos(2 * math.pi * b)


def sid(s: str) -> int:
    """Stable integer for a string key."""
    x = 1469598103934665603
    for ch in s.encode():
        x = ((x ^ ch) * 1099511628211) & MASK
    return x
