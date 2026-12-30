#!/usr/bin/env python3
"""Secondary standalone residual verifier: Python standard library only, zero shared code.

Knows nothing about symmetry groups, zonal harmonics, or the Krawczyk certifiers.
Reads the explicit 60-digit points (one per antipodal pair) from a JSON certificate and checks:
  1. Norm check in 220-bit fixed-point integer arithmetic (tolerance 2^-150, approx 7.01e-46).
  2. Pairwise separation check modulo sign using double-precision floating-point inner products
     (rejecting any pair with |x . y| > 1 - 1e-7), plus an exact fixed-point check on the closest pair.
  3. Direct evaluation of every degree-(t - 1) monomial moment in x1..x4 using 220-bit fixed-point
     integer truncation against the exact rational sphere average, with per-moment tolerance 2^-150
     (approx 7.01e-46). Lower even degrees follow by multiplying by powers of |x|^2 = 1; odd degrees
     vanish identically by antipodality.

Important accuracy note: this script performs fixed-point integer truncation without explicit
interval-radius propagation, and uses floating-point pairwise separation as a fast screening check.
It is a high-precision residual check on the serialized decimal points, complementing (and never
required by) the rigorous 384-bit Arb Krawczyk existence and separation proofs in
certify_krawczyk.py and certify_t13.py.
"""
import json
import os
import random
import sys
from fractions import Fraction

B = 220
ONE = 1 << B
TOL = 1 << (B - 150)  # 2^-150 approx 7.01e-46


def run(path, corrupt=None, corrupt_mode="rotate", override_t=None):
    with open(path) as fi:
        d = json.load(fi)
    t = override_t if override_t is not None else d["t"]
    P = [[int(Fraction(c) * ONE) for c in p] for p in d["points_mod_sign"]]

    if corrupt is not None:
        idx = corrupt % len(P)
        if corrupt_mode == "rotate":
            # Subtle perturbation: rotate one point by 1e-12 rad in the (x0, x1) plane
            p = P[idx]
            h = Fraction(1, 2 * 10**12)
            c, s = (1 - h * h) / (1 + h * h), 2 * h / (1 + h * h)
            p[0], p[1] = int(c * p[0] - s * p[1]), int(s * p[0] + c * p[1])
        elif corrupt_mode == "scale":
            # Perturb unit norm of one point by 1 + 1e-12
            p = P[idx]
            scale = Fraction(10**12 + 1, 10**12)
            P[idx] = [int(scale * coord) for coord in p]
        elif corrupt_mode == "duplicate":
            # Replace one point with another distinct point
            P[idx] = list(P[(idx + 1) % len(P)])
        else:
            raise ValueError("unknown corrupt_mode: %s" % corrupt_mode)

    assert 2 * len(P) == d["N"], "count mismatch"

    for p in P:
        if abs(sum(c * c for c in p) - (ONE << B)) > (ONE << B) >> 150:
            return False, "norm violation"

    # Double-precision floating-point separation check modulo sign, plus fixed-point check on closest pair
    f = [[c / ONE for c in p] for p in P]
    mx = 0.0
    best_pair = (0, 1)
    for i in range(len(f)):
        a, b, c, e = f[i]
        for j in range(i):
            q = f[j]
            s = abs(a * q[0] + b * q[1] + c * q[2] + e * q[3])
            if s > mx:
                mx = s
                best_pair = (i, j)
    if mx > 1 - 1e-7:
        return False, "coincident points (max |x.y| = %.12f)" % mx
    ip_exact = abs(sum(P[best_pair[0]][k] * P[best_pair[1]][k] for k in range(4))) / (ONE * ONE)
    if ip_exact > 1 - 1e-7:
        return False, "coincident points (fixed-point max |x.y| = %.12f)" % ip_exact

    deg = t - 1
    pw = []
    for p in P:
        row = []
        for c in p:
            l = [ONE]
            for _ in range(deg):
                l.append((l[-1] * c) >> B)
            row.append(l)
        pw.append(row)

    dd = lambda k: 1 if k < 1 else k * dd(k - 2)
    den = 1
    for i in range(deg // 2):
        den *= 4 + 2 * i

    worst = 0
    cnt = 0
    M = len(P)
    for a in range(deg + 1):
        for b in range(deg + 1 - a):
            ab = [(r[0][a] * r[1][b]) >> B for r in pw]
            for c in range(deg + 1 - a - b):
                e = deg - a - b - c
                s = sum(x * ((r[2][c] * r[3][e]) >> B) for x, r in zip(ab, pw)) >> B
                ex = 0
                if not (a & 1 or b & 1 or c & 1 or e & 1):
                    ex = ONE * dd(a - 1) * dd(b - 1) * dd(c - 1) * dd(e - 1) // den
                r_ = abs(s - ex * M)
                worst = max(worst, r_)
                cnt += 1
                if r_ > TOL * M:
                    return False, "moment (%d,%d,%d,%d) off by %.3e" % (a, b, c, e, r_ / ONE / M)

    return True, "%d monomials of degree %d, worst residual %.2e, max |x.y| %.6f" % (
        cnt,
        deg,
        worst / ONE / M,
        mx,
    )


if __name__ == "__main__":
    all_ok = True
    for arg in sys.argv[1:]:
        ok, m = run(arg)
        print(os.path.basename(arg), "PASS" if ok else "FAIL", m)
        ok2, m2 = run(arg, corrupt=random.Random(1).randrange(10**6), corrupt_mode="rotate")
        print("  corrupted (1e-12 rot):", "PASS (BAD)" if ok2 else "REJECTED", m2)
        all_ok &= ok and (not ok2)
    sys.exit(0 if all_ok else 1)
