"""Transmission probabilities of a Schwarzschild black hole and lower bounds for the energy density at large distance.

Units G = c = hbar = k = 1, mass of the hole M = 1 (luminosities are in units 1/M^2).  Floating point arithmetic, no interval bounds.
For each wave (l, w) the radial equation  psi_xx + (w^2 - V) psi = 0,  V = (1-2/r)(l(l+1)/r^2 + 2 s/r^3),
s = 1 for the massless scalar field with minimal coupling, s = 0 for the electromagnetic field, is solved by power series only:
a Frobenius series at the horizon, Taylor series on overlapping discs, an asymptotic series at large r.
The solution exp(iwx) at the horizon becomes  A exp(iwx) + B exp(-iwx)  at infinity;  |A|^2 - |B|^2 = 1,  G = 1/|A|^2.

  Hawking   sum (2l+1)/(2 pi) int w n G dw                n = 1/(exp(8 pi w) - 1)
  least     the same with G/(2-G)                         every stationary state that is regular at the future horizon
  zero flux the same with (1-q^2) G/(2-(1+q)G), best q    the same, and no net flux of energy
  explicit  the same with 1/cosh(I/w), I = int |V| dx     no transmission probability needed

Exit code 1 if a control fails.
"""
import cmath
import math
import sys

import numpy as np

ORDER = 60


def shift(poly, r0):
    """Taylor coefficients at r0 of the polynomial with coefficients poly (lowest order first)."""
    return [sum(c * math.comb(j, k) * r0 ** (j - k) for j, c in enumerate(poly) if j >= k) for k in range(len(poly))]


def step(p2, p1, p0, r0, h, y, dy):
    """One Taylor step of length h for p2 psi'' + p1 psi' + p0 psi = 0 from r0; returns psi and dpsi/dr at r0 + h."""
    a2 = [c * h ** j for j, c in enumerate(shift(p2, r0))]
    a1 = [c * h ** (j + 1) for j, c in enumerate(shift(p1, r0))]
    a0 = [c * h ** (j + 2) for j, c in enumerate(shift(p0, r0))]
    c = [y, dy * h]
    for n in range(ORDER):
        t = sum(a2[j] * (n - j + 2) * (n - j + 1) * c[n - j + 2] for j in range(1, len(a2)) if n - j + 2 >= 2)
        t += sum(a1[j] * (n - j + 1) * c[n - j + 1] for j in range(len(a1)) if n - j + 1 >= 1)
        t += sum(a0[j] * c[n - j] for j in range(len(a0)) if n - j >= 0)
        c.append(-t / (a2[0] * (n + 2) * (n + 1)))
    return sum(c), sum(k * v for k, v in enumerate(c)) / h


def amplitudes(w, l, s):
    lam = l * (l + 1)
    # r^2 (r-2)^2 psi'' + 2 r (r-2) psi' + (w^2 r^4 - lam r (r-2) - 2 s (r-2)) psi = 0
    p2 = [0, 0, 4, -4, 1]
    p1 = [0, -4, 2]
    p0 = [4 * s, 2 * lam - 2 * s, -lam, 0, w * w]
    # horizon: psi = t^(2iw) sum c_n t^n, t = r - 2
    b2, b1, b0 = shift(p2, 2.0), shift(p1, 2.0), shift(p0, 2.0)
    rho = 2j * w
    t = min(0.7, 1.0 / w)
    c = [1.0 + 0j]
    for n in range(1, ORDER + 20):
        q = 0
        for j in range(1, 5):
            if n - j < 0:
                break
            e = rho + n - j
            q += c[n - j] * ((b2[j + 2] if j + 2 < 5 else 0) * e * (e - 1) + (b1[j + 1] if j + 1 < 3 else 0) * e + (b0[j] if j < 5 else 0))
        e = rho + n
        c.append(-q / (b2[2] * e * (e - 1) + b1[1] * e + b0[0]))
    y = sum(v * t ** n for n, v in enumerate(c))
    dy = sum(v * (rho + n) * t ** (n - 1) for n, v in enumerate(c))      # factor t^(2iw) has modulus one and is dropped
    r = 2 + t
    end = max(60.0, (45 + 2 * lam) / w)
    while r < end:
        h = min(0.45 * (r - 2), 4.0 / w, end - r + 1e-9)
        y, dy = step(p2, p1, p0, r, h, y, dy)
        r += h
    # infinity: exp(iwx) sum d_n r^-n
    d = [1.0 + 0j]
    for n in range(0, 40):
        new = ((n * (n + 1) - lam) * d[n] - (2 * ((n - 1) * (n + 1) + s) * d[n - 1] if n else 0)) / (2j * w * (n + 1))
        if abs(new) / r ** (n + 1) > abs(d[n]) / r ** n and n > lam:
            break
        d.append(new)
    f = 1 - 2 / r
    ph = cmath.exp(1j * w * (r + 2 * math.log(r / 2 - 1)))
    hh = sum(v / r ** n for n, v in enumerate(d))
    dh = sum(-n * v / r ** (n + 1) for n, v in enumerate(d))
    up, dup = ph * hh, ph * (1j * w * hh + f * dh)
    dn, ddn = up.conjugate(), dup.conjugate()
    yx = f * dy
    det = up * ddn - dn * dup
    return (y * ddn - dn * yx) / det, (up * yx - y * dup) / det


def bounds(s, lmin, lmax, mult, nodes=44, wmax=0.95):
    xs, ws = np.polynomial.legendre.leggauss(nodes)
    w, wt = (xs + 1) / 2 * wmax, ws / 2 * wmax
    planck = w / np.expm1(8 * np.pi * w)
    q = np.linspace(-0.5, 0.9, 281)
    tot, zero, err, rows, low, high = np.zeros(3), np.zeros_like(q), 0.0, [], None, None
    for l in range(lmin, lmax + 1):
        G = []
        for x in w:
            a, b = amplitudes(float(x), l, s)
            err = max(err, abs(abs(a) ** 2 - abs(b) ** 2 - 1) / abs(a) ** 2)
            G.append(1 / abs(a) ** 2)
        G = np.array(G)
        if l == 0:
            low, high = G[0] / (16 * w[0] ** 2), G[-1]
        c = mult * (2 * l + 1) / (2 * np.pi) * wt * planck
        I = l * (l + 1) / 2 + s / 4
        row = np.array([np.sum(c * G), np.sum(c * G / (2 - G)), np.sum(c / np.cosh(np.minimum(I / w, 700)))])
        assert np.all(G / (2 - G) >= 1 / np.cosh(np.minimum(I / w, 700)) - 1e-12)
        zero += np.array([np.sum(c * (1 - k * k) * G / (2 - (1 + k) * G)) for k in q])
        tot += row
        rows.append((l, row))
    i = int(zero.argmax())
    return tot, zero[i], q[i], err, rows, low, high


def matrix_control(seed=1, trials=20000):
    """Random positive 2x2 occupation matrices with up-up entry 1: (n_out + n_in) >= G/(2-G), attained; the wrong bound G must be violated."""
    rng = np.random.default_rng(seed)
    worst, wrong = 9.0, 0
    for G in (0.05, 0.3, 0.6, 0.95):
        t, r = math.sqrt(G), math.sqrt(1 - G)
        nin = rng.random(trials) * 1.5
        c = np.sqrt(nin) * np.sqrt(rng.random(trials)) * np.exp(2j * np.pi * rng.random(trials))
        nout = G + (1 - G) * nin + 2 * t * r * c.real
        low = (nout + nin) / (G / (2 - G))
        if low.min() < 1 - 1e-12:
            return None
        wrong += int((nout + nin < G).any())      # the density of Hawking's radiation itself is not a lower bound
        k = -r * t / (1 + r * r)
        worst = min(worst, (G + (1 - G) * k * k + 2 * t * r * k + k * k) / (G / (2 - G)))
    return worst if wrong == 4 else None


def main():
    bad = []

    def control(name, ok):
        print("CONTROL", name, "ok" if ok else "FAILED")
        if not ok:
            bad.append(name)

    m = matrix_control()
    control("least density over random correlated states, attained value / G/(2-G) = %s" % (None if m is None else "%.12f" % m), m is not None and abs(m - 1) < 1e-9)
    tot, zf, q, err, rows, low, high = bounds(1, 0, 4, 1)
    for l, row in rows:
        print("scalar l=%d  Hawking %.5e  least %.5e  explicit %.5e" % (l, *row))
    control("scalar flux conservation, largest relative error %.1e" % err, err < 1e-8)
    control("low frequency G_0/(16 w^2) = %.4f" % low, abs(low - 1) < 0.02)
    control("high frequency G_0 = %.6f" % high, abs(high - 1) < 1e-3)
    print("VALUE scalar  Hawking %.4e  least %.4e  ratio %.4f  zero flux %.4e  ratio %.4f  (q = %.3f)  explicit %.4e" % (tot[0], tot[1], tot[1] / tot[0], zf, zf / tot[0], q, tot[2]))
    print("VALUE scalar  r^2 rho >= %.3e / M^2, with zero flux %.3e / M^2" % (tot[1] / 4 / math.pi, zf / 4 / math.pi))
    t1, z1, q1, e1, rows1, _, _ = bounds(0, 1, 5, 2)
    for l, row in rows1:
        print("photon l=%d  Hawking %.5e  least %.5e" % (l, row[0], row[1]))
    control("photon flux conservation, largest relative error %.1e" % e1, e1 < 1e-8)
    control("photon luminosity %.4e against 0.17 x 2.0e-4 (Page 1976, two digits)" % t1[0], abs(t1[0] / 3.4e-5 - 1) < 0.04)
    print("VALUE photon  Hawking %.4e  least %.4e  ratio %.4f  zero flux %.4e  ratio %.4f  (q = %.3f)" % (t1[0], t1[1], t1[1] / t1[0], z1, z1 / t1[0], q1))
    # size of the effect for a hole of solar mass, one scalar field
    planck_length, planck_mass, sun = 1.616255e-35, 2.176434e-8, 1.98841e30
    M = sun / planck_mass
    far = M ** 3 / tot[1] * planck_length
    T = 1 / (8 * math.pi * M)
    bath = (M / (4 * math.pi / 3 * math.pi ** 2 / 30 * T ** 4)) ** (1 / 3) * planck_length
    print("VALUE solar mass: least density r^-2 has the mass of the hole at %.1e m; heat bath of constant density at %.1e m; 1 - h far out %.1e" % (far, bath, 2 * tot[1] / M ** 2))
    print("RESULT ALL CHECKS PASSED" if not bad else "FAILED: " + "; ".join(bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
