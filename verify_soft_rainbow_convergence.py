#!/usr/bin/env python3
"""Deterministic finite-mass Delta R_* + Z f1, plus independent residue checks.

Run with Python 3, NumPy, SciPy and SymPy. All times lie on the same ray.
The optional --order and --pad flags refine the rule and expand log ranges.
No stored samples, fitted logarithms or imports of other project files.
"""

import os

for key in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[key] = "1"
import numpy as np
from scipy.special import roots_legendre
from numpy.polynomial.legendre import legvander, legint, legval

rho = np.exp(-1j * np.pi / 6)
c = 1 / (4 * np.pi)
DECADES = np.arange(2, 19)
MASSES = 10.0 ** (-DECADES)


def grid(lo, hi, n, step=2):
    a, w = roots_legendre(n)
    return (np.arange(lo, hi, step)[:, None] + step * (a + 1) / 2).ravel(), np.tile(
        w * step / 2, len(range(lo, hi, step))
    )


def prefix_matrix(n):
    a, w = roots_legendre(n)
    transform = legvander(a, n - 1).T * w * (np.arange(n) + 0.5)[:, None]
    return legval(a, legint(transform, lbnd=-1), tensor=True).T


def prefix(data, n):
    # integrate along axis zero, on panels of width two
    p = data.reshape(len(data) // n, n, -1)
    block = prefix_matrix(n) @ p
    sums = roots_legendre(n)[1] @ p
    block[1:] += sums[:-1].cumsum(axis=0)[:, None, :]
    return block.reshape(data.shape)


def one_and_ct(rs, n):
    """Eq. (6) at chi=1 and the smooth local coefficient Z in (22).
    Supply positive masses and optionally one final zero for f1 alone.
    Subtract a common radial exponential and add back log(l/scale).
    """
    z, w = grid(-120, 32, n)
    y = 1 / (1 + np.exp(z))
    x = np.exp(z) * y
    weight = w * x * y
    a, da = grid(0, 6, 2 * n)
    a = np.hstack([a, 6 + 4 * a, 30 + 14 * a])
    da = np.hstack([da, 4 * da, 14 * da])
    ref = np.exp(-1j * rho * a)
    f = []
    ct = []
    for r in rs:
        l = x * x + y * r * r
        scale = l + (x * x * y) ** (2 / 3)
        h = rho * a[:, None] / scale
        val = np.exp(-1j * h * (l + (x * x * y * h) ** 2 / 3))
        val *= 1 + x + 2 * y * (3 - 2 * x) * (x * h) ** 2 / 3
        val = (da / a) @ (val - (1 + x) * ref[:, None]) + (1 + x) * np.log(l / scale)
        f.append(val @ weight / np.pi)
        if r:
            ct.append(c * (weight @ (2 * y * np.log(l) + 4 * x * (1 - x * x) / l) - 2))
    return np.array(f), np.array(ct)


def columns(t, q, F, m, x, z, z2, a0, y0, imag=1j):
    """Six radial coefficients, with F the field strength squared."""
    u = 1 - q
    da = 4 * (m + x) - a0
    dy = m - x - y0
    # z*x=z-x and z*y=x close the moment basis. B includes the
    # field term. kapB and kapY integrate kappa*B and kappa*y.
    K = 4 * F * t**2 / 3 * (3 * m + z)
    B = 4 * (m + x) + 2 * q * q * K
    kapB = (
        F * t**3 / 3 * (4 * (2 * z - x) + 2 * q * q * 4 * F * t * t / 3 * (3 * z + z2))
    )
    kapY = F * t**3 / 3 * x
    A = da + 2 * q * q * K
    B0 = -2 * imag * dy - t * B
    C0 = 4 * imag * da + 4 * imag * q * K - 4 * q * u * kapB - 8 * imag * u * q * K
    D0 = 4 * q * (t * kapB + 2 * imag * kapY) + 8 * imag * t * q * K
    E0 = 16 * F * q * u * t * t * x + 8 * imag * F * q * (q + 1) * t * (2 * m - x)
    L0 = -16 * F * q * u * t * x
    return A, B0, C0, D0, E0, L0


def inner(T, rs, n, field, Q, pad):
    """Inner integral after the change d -> T. See Method B.
    T and the cumulative integration variable t use identical nodes.
    The six columns multiply TP, P, 1, u/T, T, T^2 respectively.
    """
    # log z integration. All four moments for all Q and masses at each t.
    a, w = grid(-120 - pad, 32 + pad, n)
    z = np.exp(a)
    y = 1 / (1 + z)
    x = z * y
    basis = np.stack([np.ones_like(z), x, z, z * z], axis=1) * ((w * x) * y)[:, None]
    mu = (rs**2)[None, :] / x[:, None] + z[:, None]
    logl = (w * x * y * y) @ np.log(x[:, None] ** 2 + y[:, None] * rs**2)
    shape = len(T), len(Q), len(rs)
    hard = np.empty((4,) + shape, complex) if field else None
    base = np.empty((2, len(T), len(rs)), complex)
    for i, t in enumerate(T):
        pick = slice(
            np.searchsorted(z, 1e-16 * np.exp(-pad) / (1 + abs(t) ** 3)),
            np.searchsorted(z, (94 + pad) / abs(t)),
        )
        weight = np.exp((-1j * t) * mu[pick])
        b = basis[pick]
        base[:, i] = b[:, :2].T @ weight
        if field:
            # Exponential is real on the common ray.
            cube = np.exp(-(abs(t) ** 3) / 3 * Q[:, None] ** 2 * z[pick])
            hard[:, i] = (cube[None, :, :] * b.T[:, None, :]) @ weight
    t = T[:, None, None]
    q = Q[None, :, None]
    u = 1 - q
    F = field**2
    if field:
        m, x, z, z2 = hard
    else:
        m, x = (b[:, None, :] for b in base)
        z = z2 = 0
    # From here m, x, z and z2 denote integrated moments of 1, x, z, z^2.
    # The two unshifted moments in base omit the inner cubic.
    a0 = 4 * (base[0] + base[1])
    y0 = base[0] - base[1]
    A, B0, C0, D0, E0, L0 = columns(
        t, q, F, m, x, z, z2, a0[:, None, :], y0[:, None, :]
    )
    # Tail of the local mass and wave integrals
    tail = prefix(np.stack([a0, y0], axis=1)[::-1], n)[::-1]
    a_tail = tail[:, 0, None, :]
    y_tail = tail[:, 1, None, :]
    P = 8 + 4 * (-q + 2 * q * (3 - 2 * u) * (field * t) ** 2 / 3)
    total = (
        t * P * (prefix(A, n) - a_tail)
        + P * (prefix(B0, n) + 2j * (y_tail + logl))
        + prefix(C0, n)
        - 4j * a_tail
        + u / t * prefix(D0, n)
        + t * prefix(E0, n)
        + t * t * prefix(L0, n)
    )
    return total


def rainbow(rs, n, pad=0):
    """Full Delta R_* at chi=1. No soft approximation in this function."""
    tau, dt = grid(-22 - pad, 48 + pad, n)
    T = rho * np.exp(tau)
    q0, w0 = grid(0, 1, 4 * n, 1)
    q0 *= 0.8
    w0 *= 0.8
    a, wa = roots_legendre(n + 2)
    q1 = 0.9 + 0.1 * a
    g, w = grid(-110 - pad, 0, n)
    u = 0.2 * np.exp(g)
    q = 1 - u
    # Only the hard block is interpolated for q>.8. Evaluate the outer
    # photon-mass and acceleration exponentials at every log u node.
    interp = legvander(1 - 10 * u, len(a) - 1) @ (
        (np.arange(len(a)) + 0.5)[:, None] * legvander(a, len(a) - 1).T * wa
    )
    weight = np.r_[w0, w * u]
    u = np.r_[1 - q0, u]
    q = np.r_[q0, q]
    r2 = rs * rs
    answer = 0
    for F in (1, 0):
        arr = inner(T, rs, n, F, np.r_[q0, q1], pad)
        s = 0
        for i, t in enumerate(T):
            val = np.vstack([arr[i, : len(q0)], interp @ arr[i, len(q0) :]])
            phase = (-1j * t) * (u * (1 + (q * t * F) ** 2 / 3))[:, None] + (
                -1j * t
            ) * (q / u)[:, None] * r2
            s += dt[i] * np.sum((weight[:, None] * np.exp(phase)) * val, axis=0)
        answer += (2 * F - 1) * s
    return -1j * c * c * answer


def residue():
    """Take the small-u pole after integrating the outer electron time first."""
    import sympy as sy

    s, u = sy.symbols("s u", positive=True)
    T, F, x, b = sy.symbols("T F x b", positive=True)
    q = 1 - u
    P = 8 + 4 * (-q + 2 * q * (3 - 2 * u) * (F * T) ** 2 / 3)
    K = sy.Rational(4, 3) * (1 - x) * (3 - 2 * x) * (F * b) ** 2
    field = 4 * (1 + x) + 2 * q * q * K
    trace = sy.expand(P * T * field).coeff(T, 3).subs(u, 0)
    projected = 4 * (1 + x + sy.Rational(2, 3) * (1 - x) * (3 - 2 * x) * (F * b) ** 2)
    assert sy.simplify(trace - 8 * F**2 * projected) == 0
    exponent = s - (3 - s) / 3
    angular = sy.integrate(u**exponent, (u, 0, 1))
    radial = sy.gamma(1 - s / 3) * (3 / F**2) ** (1 - s / 3) / 3
    # Mellin variable conjugate to r^2. Remove the simple Gamma(s) pole.
    double = sy.simplify((s * angular) * sy.gamma(1 + s) * radial)
    outer = sy.simplify(
        -sy.I * sy.Rational(1, 4) * (-sy.I) * trace / projected * double.subs(s, 0) * 2
    )
    os_density = 2 * (1 - x) * sy.log(x**2) + 4 * x * (1 - x**2) / x**2
    ct = sy.limit(x * os_density / 4, x, 0, dir="+")
    assert (outer, ct, outer + ct) == (-3, 1, -2)
    print(
        "Mellin residue in units of f1/pi: rainbow", outer, "OS", ct, "net", outer + ct
    )


def profile(r):
    """One-dimensional scale check of (16) only. v integral via K_1."""
    from scipy.integrate import quad
    from scipy.special import kv

    def kernel(t):
        z = 2 * np.sqrt(1j * rho / 3) * r * np.exp(2 * t)
        return z * kv(1, z)

    end = np.log(1 / r) / 2 + 3
    return (
        -24
        * c
        * sum(
            unit
            * quad(lambda t: part(kernel(t)), 0, end, epsabs=2e-13, epsrel=2e-13)[0]
            for unit, part in ((1, np.real), (1j, np.imag))
        )
    )


def compute(n, pad=0):
    f, z = one_and_ct(np.r_[MASSES, 0.0], n)
    R = rainbow(MASSES, n, pad)
    return R, z * f[:-1], f


def run(n, pad):
    if not __debug__:
        raise RuntimeError("Run without -O to enable verification.")
    residue()
    log = np.log(10)
    R, Z, f = compute(n, pad)
    target = -2 * f[-1] / np.pi
    slope = np.diff(R + Z) / log
    model = (profile(MASSES[-1]) - profile(MASSES[-2])) / log
    print(f"chi=1  order={n}  pad={pad}  f1(0)={f[-1]:.12f}")
    print(f"1D profile slope / f1={model:.12f}  expected={-3 / np.pi:.12f}")
    print(f"prediction per log={target:.12f}  raw per decade={log * target:.12f}")
    print(
        "k   Delta R_*(r) + Z(r) f1(r)      raw change to r/10          change / log(10)            abs error"
    )
    for k, val, d in zip(DECADES, R + Z, slope):
        print(f"{k:2d}  {val: .9f}  {d * log: .9f}  {d: .9f}  {abs(d - target):.3g}")
    print(f"{DECADES[-1]:2d}  {(R + Z)[-1]: .9f}")
    for name, v, expected in [("rainbow", R, -3), ("OS", Z, 1), ("sum", R + Z, -2)]:
        ratio = np.pi * (v[-1] - v[-2]) / (f[-1] * log)
        print(f"last {name} slope in units of f1/pi = {ratio:.10f}")
        assert abs(ratio - expected) < 2e-6
    rivals = np.array([0.0, -1.0, -1.5, -2.5, -3.0]) * f[-1] / np.pi
    print("nearest alternative distance = %.8g" % min(abs(slope[-1] - rivals)))
    assert abs(model + 3 / np.pi) < 1e-11
    assert np.all(np.isfinite(slope)) and abs(slope[-1] - target) < 5e-7
    assert np.all(np.diff(abs(slope[-7:] - target)) < 0)
    assert min(abs(slope[-1] - rivals)) > 0.16
    print("Finite-mass rainbow and counterterm checks passed")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, default=20)
    parser.add_argument(
        "--pad", type=int, default=0, help="extra log range (even integer)"
    )
    args = parser.parse_args()
    if args.pad < 0 or args.pad % 2:
        parser.error("pad must be nonnegative and even")
    run(args.order, args.pad)
