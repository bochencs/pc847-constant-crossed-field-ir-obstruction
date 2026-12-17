"""All-topology decade increments at chi=1. Use --legacy for the old absolute-value sampler."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_soft_rainbow_convergence as soft
import numpy as np
from scipy.stats import qmc
from scipy.integrate import quad
import moments

rho = np.exp(-1j * np.pi / 6)
c0 = 1 / (4 * np.pi)
rs = np.array([0.1, 0.01, 0.001, 0.0001])
E = lambda t: np.exp(1j * t)


def single(s, v, f):
    h = s + v
    x = s / h
    q = 1 - x
    return (
        -x * s * (1 + (f * q * s) ** 2 / 3),
        h,
        4 * (1 + x + 2 * q * (3 - 2 * x) * (f * s) ** 2 / 3),
    )


def kernel(pair):
    phase, h, N = pair
    return E(phase) * N / h**2


def selfenergy(r):
    # integrate in s and v on logarithmic scales by product Gauss
    t, y = np.polynomial.legendre.leggauss(52)
    t = (np.arange(-40, 30, 2)[:, None] + 1 + t).flatten()
    w = np.tile(y, len(t) // len(y))
    s = rho * np.exp(t)[:, None]
    v = rho * np.exp(t)
    val = (
        (kernel(single(s, v, 1)) - kernel(single(s, v, 0)))
        * s
        * v
        * w
        * w[:, None]
        * E(-v * r * r)
    )
    return c0 * val.sum()


def extra(r):
    def z(x):
        l = x * x + (1 - x) * r * r
        return 2 * (1 - x) * np.log(l) + 4 * x * (1 - x * x) / l

    return c0 * (quad(z, 0, 1, points=[r], epsabs=1e-12, epsrel=1e-12)[0] - 2)


def moment(fn, a, b, c, v, w, f):
    H, U, N = fn(a, b, c, v, w, f)
    return E(H) * N / U**2


def remap(x):
    # Concentrate sample points near both zero virtual time and large virtual time.
    return x * x / (x * x + (1 - x) ** 2), 2 * x * (1 - x) / (x * x + (1 - x) ** 2) ** 2


def pairmap(t, p):
    # Invert a 50/50 mixture covering both vacuum and field photon-time scales
    a = t * (1 + t)
    b = a + t**4
    j = (a + b) * (1 - 2 * p)
    root = (j * j + 16 * p * (1 - p) * a * b) ** 0.5
    if isinstance(p, np.ndarray):
        val = np.where(
            p > 0.5,
            (root - j) / (4 * (1 - p)),
            4 * p * a * b / np.where(p > 0.5, 1, root + j),
        )
    else:
        val = (root - j) / (4 * (1 - p)) if p > 0.5 else 4 * p * a * b / (root + j)
    return val, 2 / (a / (a + val) ** 2 + b / (b + val) ** 2)


def rainbow(pts, f):
    z, y, u, j, p = pts
    y, dy = remap(y)
    j, dj = remap(j)
    p, dp = remap(p)
    # outer split, time and ratio. Truncate far in the damped tail at r >= 1e-4
    L = np.log1p(500000)
    d = np.expm1(z * L)
    b = u / (1 - u)
    v, dv = pairmap(d, y)
    w, dw = pairmap(b, j)
    jac = dy * dj * dp * L * (1 + d) * d * dv * dw / (1 - u) ** 2 * rho**5
    a = rho * d * p
    b = b * rho
    c = rho * d * (1 - p)
    v = v * rho
    w = w * rho
    h = w + b
    x = b / h
    A = moment(moments.A, a, b, c, v, w, f)
    Z = moment(moments.Z, a, b, c, v, w, f)
    R = moment(moments.R, a, b, c, v, w, f)
    m = A * E(-x * b) * (2 + 2 * x) / h**2
    k = Z * E(-h) * 2 * (1 - x) / h**2
    return np.array(
        [
            (-1j * c0**2)
            * jac
            * (R * E(-r * r * (v + w)) - m * E(-r * r * (v + w)) + k * E(-r * r * v))
            for r in rs
        ]
    )


def crossed(pts, f):
    z, y, u, j, p = pts
    y, dy = remap(y)
    j, dj = remap(j)
    p, dp = remap(p)
    d = z / (1 - z)
    e = u / (1 - u)
    b = np.minimum(d, e) * p
    v, dv = pairmap(d, y)
    w, dw = pairmap(e, j)
    jac = (
        dy * dj * dp * np.minimum(d, e) * dv * dw / (1 - u) ** 2 / (1 - z) ** 2 * rho**5
    )
    a = rho * (d - b)
    c = rho * (e - b)
    b = rho * b
    v = rho * v
    w = rho * w
    X = moment(moments.X, a, b, c, v, w, f)
    h1 = a + b + v
    h2 = b + c + w
    sub1 = -2j * E(-h1) * kernel(single(c, w, f)) / h1**3
    sub2 = -2j * E(-h2) * kernel(single(a, v, f)) / h2**3
    return np.array(
        [
            (-1j * c0**2)
            * jac
            * (X * E(-r * r * (v + w)) + sub1 * E(-r * r * w) + sub2 * E(-r * r * v))
            for r in rs
        ]
    )


def rank_traces(f, l, s, x, q, k, G):
    # Differentiate the coefficient of k_+ before restricting lambda to x.
    t2 = 2 * f * l * s * x**3 - 2j / G - 2j * x / G + 2 * k * x * x - 2 * x**3
    return t2 + 8 * f * l * s * x * q + 4 * l * l, t2


def ward_weight(v, r, gpart, pol):
    # i v k^2 integrated by parts against the massive photon phase.
    return 1j * v * pol - (1 - 1j * r * r * v) * gpart


def changes(t):
    small = soft.MASSES[1:, None] ** 2
    step = soft.MASSES[:-1, None] ** 2 - small
    return -E(-small * t) * np.expm1(-1j * step * t)


def bubble(pts, f, extended=False):
    z, y, t, u, _ = pts
    y, dy = remap(y)
    if extended:
        limit = log_span(f)
        s = np.expm1(z * limit)
        ds = (1 + s) * limit
        v, dv = photon(s, y, f)
    else:
        s = z / (1 - z)
        ds = 1 / (1 - z) ** 2
        v, dv = pairmap(s, y)
    h = t / (1 - t)
    jac = dy * dv * ds / (1 - t) ** 2 * rho**3
    s = s * rho
    v = v * rho
    h = h * rho
    B = u * (1 - u)
    H, G, N = single(s, v + B * h, f)
    x = s / G
    q = 1 - x
    Delta = h**3 * B**2 * f**2 * x / (3 * G)
    phase = E(H - Delta * x * G)
    gpart = 2 * B * (phase * (N + 4 * Delta) / G**2 - kernel(single(s, v, f)))
    l = -s * f * q * x
    k = -s * s * f * f * x * q * (2 - 3 * x) / 3 - Delta
    t1, t2 = rank_traces(f, l, s, x, q, k, G)
    pol = 2 * f * f * h * h * B * phase / (3 * G**2) * ((1 - B) * t1 + (1 + 2 * B) * t2)
    if extended:
        big = soft.MASSES[:-1, None]
        small = soft.MASSES[1:, None]
        # Exact finite difference, including the derivative of the massive factor.
        delta = (
            changes(v) * ward_weight(v, small, gpart, pol)
            - 1j * (big**2 - small**2) * v * E(-(big**2) * v) * gpart
        )
        return jac * c0 / np.pi * E(-h) / h * delta
    return np.array(
        [
            jac * c0 / np.pi * E(-h - v * r * r) / h * ward_weight(v, r, gpart, pol)
            for r in rs
        ]
    )


def run(m, n):
    f1 = np.array([selfenergy(r) for r in rs])
    extra_term = f1 * np.array([extra(r) for r in rs])
    print("f1", f1, "extra", extra_term, flush=True)
    records = []
    for i in range(n):
        engine = qmc.Sobol(5, scramble=True, seed=847 + i)
        total = np.zeros((3, len(rs)), complex)
        for j in range(2 ** max(0, m - 12)):
            pts = engine.random(2 ** min(12, m)).T
            for k, func in enumerate([rainbow, crossed, bubble]):
                far = func(pts, 1) - func(pts, 0)
                total[k] += far.sum(axis=1) / 2**m
        records.append(total)
        print(i, total.sum(axis=0) + extra_term, flush=True)
    mean = np.mean(records, axis=0)
    dev = np.std(records, axis=0) / np.sqrt(n)
    print("R X B", mean, "spread", dev, "combined", mean.sum(axis=0) + extra_term)
    print(
        "increment",
        (np.diff(mean.sum(axis=0) + extra_term) / np.log(10)),
        "massless prediction",
        -2 / np.pi * soft.one_and_ct([0.0], 18)[0][0],
    )
    os.makedirs("diagnostics", exist_ok=True)
    np.savez("diagnostics/common%d.npz" % m, raw=records, extra=extra_term, f1=f1)


def log_span(f):
    return np.log1p(64 / soft.MASSES[-1] ** (0.5 if f else 1.0))


def photon(d, p, f):
    scale = d * (1 + d) + f * f * d**4 / 3
    return scale * p / (1 - p), scale / (1 - p) ** 2


def crossed_changes(pts, f):
    # Order the spanning durations a+b <= b+c using reflection. This puts
    # the short interval first in the source polynomial to avoid cancellation.
    z, y, u, j, p = pts
    y, dy = remap(y)
    j, dj = remap(j)
    L = log_span(f)
    d = np.expm1(L * z)
    e = np.expm1(L * z * u)
    b = e * p
    v, dv = photon(e, y, f)
    w, dw = photon(d, j, f)
    jac = 2 * dy * dj * e * (1 + d) * (1 + e) * L**2 * z * dv * dw * rho**5
    a = rho * (e - b)
    c = rho * (d - b)
    b = rho * b
    v = rho * v
    w = rho * w
    X = moment(moments.X, a, b, c, v, w, f)
    h1 = a + b + v
    h2 = b + c + w
    sub1 = -2j * E(-h1) * kernel(single(c, w, f)) / h1**3
    sub2 = -2j * E(-h2) * kernel(single(a, v, f)) / h2**3
    # Take differences before integrating. The common UV constant drops out.
    return (
        -1j * c0**2 * jac * (X * changes(v + w) + sub1 * changes(w) + sub2 * changes(v))
    )


def extended_run(m, n):
    if n < 2 or m < 1:
        raise ValueError("Use at least two scrambles and a positive exponent")
    R, Z, f = soft.compute(20)
    records = []
    for i in range(n):
        engine = qmc.Sobol(5, scramble=True, seed=847 + i)
        total = np.zeros((2, len(soft.MASSES) - 1), complex)
        for _ in range(2 ** max(0, m - 12)):
            points = engine.random(2 ** min(12, m)).T
            for F, sign in [(1, 1), (0, -1)]:
                total[0] += sign * crossed_changes(points, F).sum(axis=1)
                total[1] += sign * bubble(points, F, True).sum(axis=1)
        records.append(total / (2**m * np.log(10)))
    records = np.array(records)
    X, B = records.mean(axis=0)
    estimates = records.sum(axis=1) + np.diff(R + Z) / np.log(10)
    err = estimates.std(axis=0, ddof=1) / np.sqrt(n)
    pred = -2 * f[-1] / np.pi
    print(f"chi=1, {n} scrambles x 2^{m} for X and B, deterministic R and OS")
    print(
        "k     X / log step           B / log step           full / log step           scramble SE   raw full change"
    )
    for k, x, b, t, s in zip(soft.DECADES, X, B, estimates.mean(axis=0), err):
        print(f"{k:2d}  {x: .3e}  {b: .3e}  {t: .8f}  {s:.2g}  {t * np.log(10): .8f}")
    print(f"massless prediction per log {pred:.10f}, per decade {pred * np.log(10):.10f}")
    if (
        not np.isfinite(records).all()
        or abs(estimates.mean(axis=0)[-1] - pred) > 1.0e-4
    ):
        raise ArithmeticError("Check the quadrature resolution")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m", nargs="?", type=int, default=14)
    parser.add_argument("n", nargs="?", type=int, default=4)
    parser.add_argument("--legacy", action="store_true")
    args = parser.parse_args()
    (run if args.legacy else extended_run)(args.m, args.n)
