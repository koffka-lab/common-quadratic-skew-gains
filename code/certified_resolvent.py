"""Exact rational rank-two solve followed by checked binary64 rounding.

The guarantee concerns the supplied finite binary64 f, k and theta, not
errors in evaluating a nonlinear field or a complete time-stepping method.
Every intermediate is rational. Returned components are nearest binary64,
ties to even. A nonfinite rounded output raises OverflowError. This is an
accuracy-oriented reference kernel; rational arithmetic has variable bit cost.
"""
from fractions import Fraction as F
import math
import struct
import sys
import numpy as np

if (sys.float_info.radix, sys.float_info.mant_dig, sys.float_info.max_exp) != (2, 53, 1024):
    raise RuntimeError('IEEE binary64 Python floats required')

_OVERFLOW = F.from_float(sys.float_info.max) + F(2)**970


def _even(x):
    return (struct.unpack('>Q', struct.pack('>d', x))[0] & 1) == 0


def round_binary64(q):
    """Round an exact rational and verify its nearest-neighbour certificate."""
    if abs(q) >= _OVERFLOW:
        raise OverflowError('exact component rounds outside finite binary64')
    c = float(q)
    if not math.isfinite(c):
        raise ArithmeticError('unexpected nonfinite rounding candidate')
    distance = abs(q - F.from_float(c))
    for direction in [-math.inf, math.inf]:
        neighbour = math.nextafter(c, direction)
        if math.isfinite(neighbour):
            other = abs(q - F.from_float(neighbour))
            if distance > other or (distance == other and not _even(c)):
                raise ArithmeticError('nearest-even rounding check failed')
    return c


def exact_resolvent(f, k, theta):
    """Return exact rational components for the supplied binary64 inputs."""
    f = np.asarray(f, dtype=float)
    k = np.asarray(k, dtype=float)
    theta = float(theta)
    if f.ndim != 1 or k.ndim != 1 or not k.size or f.size != k.size + 1:
        raise ValueError('expected f of length p+1 and k of length p >= 1')
    if not np.all(np.isfinite(f)) or not np.all(np.isfinite(k)):
        raise ValueError('finite binary64 field and skew entries required')
    if not math.isfinite(theta) or theta < 0:
        raise ValueError('finite nonnegative strength required')
    ff = [F.from_float(float(v)) for v in f]
    kk = [F.from_float(float(v)) for v in k]
    tt = F.from_float(theta)
    denominator = 1 + tt*tt*sum((v*v for v in kk), F(0))
    gy = (ff[-1] + tt*sum((v*w for v, w in zip(kk, ff[:-1])), F(0))) / denominator
    return [v-tt*w*gy for v, w in zip(ff[:-1], kk)] + [gy]


def apply_resolvent(f, k, theta, return_exact=False):
    exact = exact_resolvent(f, k, theta)
    rounded = np.array([round_binary64(v) for v in exact], dtype=float)
    return (rounded, exact) if return_exact else rounded


def rotating_field(x, theta):
    """Original rotating model evaluated in binary64, then exact-input solve."""
    x = np.asarray(x, dtype=float)
    y = float(x[-1])
    v = np.array([1., .25*math.cos(float(x[1]))])
    u = 20*math.tanh(y/20)
    e = math.exp(-2*abs(y/20))
    q = 4*e/(1+e)**2
    return apply_resolvent(np.r_[4*x[:2]+u*v, y], q*v/2, theta)
