"""Scaled rank-two resolvent evaluation for finite real binary64 inputs.

The implementation avoids forming theta**2 and avoids reconstructing the
active update by subtracting two field-sized terms. It does not guarantee
normwise or componentwise relative accuracy, prevent underflow, or repair
inaccuracies in q, v, or f. Projection roundoff can dominate a mostly active
update. A coefficient can underflow before multiplication by a large field
component, losing an otherwise representable contribution. See the separate
verify_revision_v521.py adversarial diagnostics.
"""
import math
import numpy as np


def resolvent_coefficients(theta, norm_k):
    """Return 1/(1+t*t), t/(1+t*t), t=theta*norm_k, without overflow in t."""
    if not (math.isfinite(theta) and math.isfinite(norm_k)) or theta < 0 or norm_k < 0:
        raise ValueError('theta and norm_k must be finite and nonnegative')
    if theta == 0 or norm_k == 0:
        return 1.0, 0.0
    mt, et = math.frexp(theta)
    mk, ek = math.frexp(norm_k)
    mantissa, exponent = math.frexp(mt * mk)
    exponent += et + ek
    if exponent <= 0:
        t = math.ldexp(mantissa, exponent)
        divisor = 1.0 + t*t
        return 1.0/divisor, t/divisor
    reciprocal = math.ldexp(1.0/mantissa, -exponent)
    divisor = 1.0 + reciprocal*reciprocal
    return reciprocal*reciprocal/divisor, reciprocal/divisor


def apply_resolvent(f, k, theta, return_active=False):
    """Apply the resolvent of K=[[0,k],[-k.T,0]] to f.

    k must have a representable Euclidean norm; dot products and returned
    components must be finite. These are implementation domain restrictions,
    not additional hypotheses of the exact-arithmetic theorems.
    """
    f=np.asarray(f,dtype=float); k=np.asarray(k,dtype=float)
    if f.ndim != 1 or k.ndim != 1 or f.size != k.size+1 or not k.size:
        raise ValueError('expected f of length p+1 and k of length p >= 1')
    if not np.all(np.isfinite(f)) or not np.all(np.isfinite(k)):
        raise ValueError('finite input arrays required')
    norm_k=math.hypot(*k)
    c0,c1=resolvent_coefficients(float(theta),norm_k)
    if norm_k == 0 or theta == 0:
        out=f.copy()
        if return_active:
            return out, None
        return out
    e=k/norm_k
    parallel=float(np.dot(e,f[:-1]))
    if not math.isfinite(parallel):
        raise FloatingPointError('projection overflow')
    perpendicular=(np.zeros_like(k) if k.size == 1 else f[:-1]-parallel*e)
    gz=c0*parallel-c1*f[-1]
    gy=c1*parallel+c0*f[-1]
    out=np.r_[perpendicular+gz*e,gy]
    if not np.all(np.isfinite(out)):
        raise FloatingPointError('nonfinite reconstructed update')
    return (out,np.array([gz,gy])) if return_active else out


def rotating_field(x,theta):
    x=np.asarray(x,dtype=float); y=float(x[-1])
    v=np.array([1.,.25*math.cos(float(x[1]))])
    u=20*math.tanh(y/20)
    # Algebraically sech(y/20)^2; avoids 1-tanh(.)^2 cancellation.
    e=math.exp(-2*abs(y/20))
    q=4*e/(1+e)**2
    f=np.r_[4*x[:2]+u*v,y]
    return apply_resolvent(f,q*v/2,theta)


def sharp_constant(a,b,S):
    if a <= 0 or b <= 0 or not (0 <= S < 2*b):
        raise ValueError('a,b > 0 and 0 <= S < 2b required')
    chi=S/(2*b)
    return (a+b+math.sqrt((a-b)**2+4*a*b*chi*chi))/(2*(1-chi*chi))
