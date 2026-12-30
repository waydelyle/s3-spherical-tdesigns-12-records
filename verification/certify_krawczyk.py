#!/usr/bin/env python3
"""Rigorous 384-bit Krawczyk existence certificate for G-invariant antipodal spherical t-designs on S^3.

Written in python-flint (Arb ball arithmetic) independently of the search engine.

Point set: union of K orbits {l x_a conj(r) : (l, r) in Gamma} together with antipodes, where
Gamma = {(l, r) in L x R : phi(l) = psi(r)} is a finite subgroup of unit quaternions modulo sign.
Orbits may be free (stabilizer order q_a = 1, size |Gamma| modulo sign) or lie on a special stratum
with cyclic stabilizer of order q_a > 1 (size |Gamma| / q_a modulo sign; e.g., t = 47 uses 29 free
orbits of size 192 and 1 stabilizer-order-2 orbit of size 96). Weighting each orbit representative
by 1 / q_a assigns exact equal weight 1 / N to every expanded point on S^3.

Because Gamma is a finite group and the point set is antipodal, the set is a spherical (2n + 1)-design
iff for every k = 1..n and every Gamma-invariant harmonic h of degree 2k, sum_a (1 / q_a) h(x_a) = 0.
A spanning set of invariants is h_p(x) = avg_g U_{2k}(<g x, p>) for rational unit poles p. The script
proves dim(invariants) = e(k) via the character formula (an Arb ball enclosing a unique integer) and
proves linear independence of e(k) poles via a nonsingular Gram matrix. Finally, it rounds the refined
representatives to 75-digit decimal centers (stored verbatim in the JSON certificate) and runs a
384-bit Krawczyk interval-Newton test on a coordinate box of radius 2^-200 around those exact decimal
centers, plus rigorous pairwise separation bounds across the entire box.
"""
import json
import math
import random
import re
import sys
import time
from flint import arb, arb_mat, ctx, fmpq

PREC_BITS = 384
CENTER_DIGITS = 75
POINT_DIGITS = 60
ctx.prec = PREC_BITS


def qmul(a, b):
    return (
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    )


def cis(num, den):
    """Quaternion rotation by 2*pi*num/den about the k axis."""
    q = fmpq(num, den)
    z = arb(0)
    return (arb.cos_pi_fmpq(q), z, z, arb.sin_pi_fmpq(q))


def factor(name):
    """Elements of C_n or D_n as (quaternion, rotation_index, flip_bit)."""
    m = re.fullmatch(r"([CD])(\d+)", name)
    assert m, name
    n = int(m[2])
    out = []
    for k in range(n):
        out.append((cis(k, n), k, 0))
        if m[1] == "D":
            out.append((qmul(cis(k, n), (arb(0), arb(1), arb(0), arb(0))), k, 1))
    return out


def build(spec):
    L, R, m, cl, cr = spec["L"], spec["R"], spec["m"], spec["chiL"], spec["chiR"]
    for nm, c in ((L, cl), (R, cr)):
        n = int(nm[1:])
        assert (n * c[0]) % m == 0
        if nm[0] == "D":
            assert (2 * c[1]) % m == 0 and (2 * c[0]) % m == 0
    els = []
    for l, k, f in factor(L):
        for r, k2, f2 in factor(R):
            if (cl[0] * k + cl[1] * f - cr[0] * k2 - cr[1] * f2) % m == 0:
                els.append((l, r))
    return els


def matrix(l, r):
    rc = (r[0], -r[1], -r[2], -r[3])
    cols = []
    for j in range(4):
        e = [arb(0)] * 4
        e[j] = arb(1)
        cols.append(qmul(qmul(l, tuple(e)), rc))
    return [[cols[j][i] for j in range(4)] for i in range(4)]


def dims(els, n):
    """Multiplicity of the trivial representation in H_{2k}(S^3) = V_k x V_k via character averages."""
    tot = [arb(0)] * (n + 1)

    def chi(q):
        y = 4 * q[0] * q[0] - 2
        c = [arb(1), y + 1]
        while len(c) <= n:
            c.append(y * c[-1] - c[-2])
        return c

    for l, r in els:
        a, b = chi(l), chi(r)
        for k in range(n + 1):
            tot[k] += a[k] * b[k]
    out = []
    for k in range(n + 1):
        v = tot[k] / len(els)
        z = v.unique_fmpz()
        assert z is not None and v.rad() < 1e-30
        out.append(int(z))
    return out


def zonal(rows, x, k):
    """Evaluate avg_g U_{2k}(<g x, p>) and its R^4 gradient; rows = [g^T p]."""
    s = arb(0)
    g = [arb(0)] * 4
    for a in rows:
        t = a[0] * x[0] + a[1] * x[1] + a[2] * x[2] + a[3] * x[3]
        y = 4 * t * t - 2
        w0, w1, d0, d1 = arb(1), y + 1, arb(0), arb(1)
        for _ in range(k - 1):
            w0, w1, d0, d1 = w1, y * w1 - w0, d1, w1 + y * d1 - d0
        s += w1
        c = 8 * t * d1
        for i in range(4):
            g[i] += c * a[i]
    m = len(rows)
    return s / m, [z / m for z in g]


def ratpole(rng):
    while True:
        v = [rng.randint(-9, 9) for _ in range(4)]
        n = sum(z * z for z in v)
        if n:
            break
    q = [
        v[0] ** 2 - v[1] ** 2 - v[2] ** 2 - v[3] ** 2,
        2 * v[0] * v[1],
        2 * v[0] * v[2],
        2 * v[0] * v[3],
    ]
    return [arb(fmpq(z, n)) for z in q]


def mid(M):
    return arb_mat([[M[i, j].mid() for j in range(M.ncols())] for i in range(M.nrows())])


def format_orbit_decomposition(sizes):
    counts = {}
    order = []
    for sz in sizes:
        if sz not in counts:
            counts[sz] = 0
            order.append(sz)
        counts[sz] += 1
    return " + ".join("%d x %d" % (counts[sz], sz) for sz in order)


def stratum(x, mats, tol=1e-7):
    """Stabilizer (modulo sign) of x in Gamma and an orthonormal basis for its fixed subspace.

    Returns (stabilizer_indices, basis_columns). For a generic point, returns ([0], I_4).
    For a non-free point with cyclic stabilizer generated by g, verifies (e g)^q = +I exactly
    by matching powers against the finite group list, confirms trace(projector) == 2, and
    returns an orthonormal 2D basis for the fixed plane.
    """
    I4 = [[arb(int(i == j)) for j in range(4)] for i in range(4)]
    X = [float(c) for c in x]
    F = [[[float(c) for c in r] for r in g] for g in mats]
    ip = [sum(X[i] * sum(g[i][j] * X[j] for j in range(4)) for i in range(4)) for g in F]
    S = [i for i, v in enumerate(ip) if abs(abs(v) - 1) < tol]
    if len(S) == 1:
        assert S == [0]
        return S, I4
    for i in S[1:]:
        e = 1 if ip[i] > 0 else -1
        A = arb_mat(mats[i]) * e
        Pw = [arb_mat(I4)]
        idx = {0}
        while True:
            B = Pw[-1] * A
            hit = [
                j
                for j in range(len(mats))
                if all(B[a, b].overlaps(mats[j][a][b]) for a in range(4) for b in range(4))
                or all((-B[a, b]).overlaps(mats[j][a][b]) for a in range(4) for b in range(4))
            ]
            assert len(hit) == 1
            if hit[0] == 0:
                assert B[0, 0] > 0
                break
            idx.add(hit[0])
            Pw.append(B)
        if idx != set(S):
            continue
        P = sum(Pw[1:], Pw[0]) / len(Pw)
        tr = sum((P[a, a] for a in range(4)), arb(0)).unique_fmpz()
        assert tr is not None and int(tr) == 2
        cols = sorted(range(4), key=lambda c: -float(P[c, c].mid()))
        b1 = [P[a, cols[0]] for a in range(4)]
        n1 = sum((c * c for c in b1), arb(0)).sqrt()
        b1 = [c / n1 for c in b1]
        for c in cols[1:]:
            v = [P[a, c] for a in range(4)]
            d = sum((v[a] * b1[a] for a in range(4)), arb(0))
            v = [v[a] - d * b1[a] for a in range(4)]
            nn = sum((z * z for z in v), arb(0)).sqrt()
            if nn > 0.1:
                return S, [[b1[a], v[a] / nn] for a in range(4)]
    raise SystemExit("stratum not resolved")


def main(path, outpath, corrupt=0.0):
    t0 = time.time()
    W = json.load(open(path))
    n = W["n"]
    els = build(W["group"])
    G = len(els)
    assert G == W["order"]
    mats = [matrix(l, r) for l, r in els]
    e = dims(els, n)
    E = sum(e[1:])
    assert e[0] == 1

    X = [[arb(c) for c in p] for p in W["reps"]]
    K = len(X)
    ST = [stratum(x, mats) for x in X]
    Bs = [b for _, b in ST]
    dm = [len(b[0]) for b in Bs]
    off = [sum(dm[:a]) for a in range(K)]
    wt = [arb(1) / len(q) for q, _ in ST]
    orbit_sizes = [G // len(q) for q, _ in ST]
    M = sum(orbit_sizes)
    X = [
        [sum((Bs[a][i][j] * X[a][i] for i in range(4)), arb(0)).mid() for j in range(dm[a])]
        for a in range(K)
    ]
    X0 = X
    lift = lambda a, u: [sum((Bs[a][i][j] * u[j] for j in range(dm[a])), arb(0)) for i in range(4)]
    assert 2 * M == W["N"] and 2 * n + 1 == W["t"]

    rng = random.Random(5)
    eqs = []
    for k in range(1, n + 1):
        if not e[k]:
            continue
        for _ in range(20):
            poles = [ratpole(rng) for _ in range(e[k])]
            rows = [
                [
                    [g[0][j] * p[0] + g[1][j] * p[1] + g[2][j] * p[2] + g[3][j] * p[3] for j in range(4)]
                    for g in mats
                ]
                for p in poles
            ]
            Gm = arb_mat([[zonal(rw, p, k)[0] / (2 * k + 1) for p in poles] for rw in rows])
            det = Gm.det()
            if not det.contains(0):
                break
        else:
            raise SystemExit("pole independence not proved")
        P = mid(Gm.inv())
        assert not P.det().contains(0)
        eqs.append((k, rows, P))

    D = E + K
    V = sum(dm)

    def system(Y):
        F = [[arb(0)] for _ in range(D)]
        J = [[arb(0)] * V for _ in range(D)]
        for a, u in enumerate(Y):
            y = lift(a, u)
            o = 0
            for k, rows, P in eqs:
                vals = [zonal(rw, y, k) for rw in rows]
                q = len(rows)
                B = P * arb_mat([[v] + g for v, g in vals])
                for i in range(q):
                    F[o + i][0] += wt[a] * B[i, 0]
                    for j in range(dm[a]):
                        J[o + i][off[a] + j] = wt[a] * sum(
                            (B[i, 1 + r] * Bs[a][r][j] for r in range(4)), arb(0)
                        )
                o += q
            F[E + a][0] = sum((c * c for c in u), arb(0)) - 1
            for j in range(dm[a]):
                J[E + a][off[a] + j] = 2 * u[j]
        return arb_mat(F), arb_mat(J)

    # High-precision Newton refinement (minimum-norm steps on midpoints)
    for _ in range(14):
        F, J = system(X)
        F, J = mid(F), mid(J)
        nrm = max(abs(float(F[i, 0])) for i in range(D))
        if nrm < 1e-90:
            break
        S = J * J.transpose()
        st = J.transpose() * S.solve(F)
        X = [[(X[a][j] - st[off[a] + j, 0]).mid() for j in range(dm[a])] for a in range(K)]

    shift = max(abs(float(X[a][j] - X0[a][j])) for a in range(K) for j in range(dm[a]))
    if corrupt:
        X[0] = [X[0][0] + arb(corrupt)] + X[0][1:]

    # Round centers to exact 75-digit decimal strings and certify directly at these serialized centers
    centers_str = [[c.str(CENTER_DIGITS, radius=False) for c in u] for u in X]
    X_dec = [[arb(s) for s in u] for u in centers_str]

    F, J = system(X_dec)
    A = [[float(J[i, j]) for j in range(V)] for i in range(D)]
    free = list(range(V))
    piv = []
    rowsleft = list(range(D))
    for _ in range(D):
        bi, bj, b = -1, -1, 0.0
        for i in rowsleft:
            for j in free:
                if abs(A[i][j]) > b:
                    b, bi, bj = abs(A[i][j]), i, j
        assert b > 1e-9, "rank deficient"
        piv.append(bj)
        free.remove(bj)
        rowsleft.remove(bi)
        for i in rowsleft:
            f = A[i][bj] / A[bi][bj]
            if f:
                for j in free:
                    A[i][j] -= f * A[bi][j]
    piv.sort()
    fixed_coords = [j for j in range(V) if j not in piv]

    R = arb(2) ** (-200)
    Js = arb_mat([[J[i, j] for j in piv] for i in range(D)])
    Yp = mid(mid(Js).inv())
    ball = lambda c: c + arb(0, R)
    box = [[ball(X_dec[a][j]) if off[a] + j in piv else X_dec[a][j] for j in range(dm[a])] for a in range(K)]
    _, Jb = system(box)
    Jb = arb_mat([[Jb[i, j] for j in piv] for i in range(D)])
    C = arb_mat([[arb(1) if i == j else arb(0) for j in range(D)] for i in range(D)]) - Yp * Jb
    contr = max(sum((abs(C[i, j]).upper() for j in range(D)), arb(0)) for i in range(D))
    yf = Yp * F
    resid = max(abs(yf[i, 0]).upper() for i in range(D))
    rel_rad = (resid + contr * R) / R
    ok = bool(resid + contr * R < R) and bool(contr < 1)

    # Rigorous pairwise distinctness of all M points modulo sign across the entire Krawczyk box
    ybox = [lift(a, u) for a, u in enumerate(box)]
    orb = [
        [[g[i][0] * y[0] + g[i][1] * y[1] + g[i][2] * y[2] + g[i][3] * y[3] for i in range(4)] for g in mats]
        for y in ybox
    ]
    mx = arb(0)
    sep = True
    for a in range(K):
        for b in range(K):
            for ig, z in enumerate(orb[b]):
                if a == b and ig in ST[a][0]:
                    continue
                d = abs(sum((ybox[a][i] * z[i] for i in range(4)), arb(0)))
                if not d < 1 - arb("1e-9"):
                    sep = False
                if d.mid() > mx.mid():
                    mx = d
    min_chord = (arb(2) - arb(2) * mx).sqrt()

    rep = dict(
        t=2 * n + 1,
        N=2 * M,
        L_so3=n,
        M_so3=M,
        group=W["group"],
        order=G,
        orbits=K,
        orbit_sizes=orbit_sizes,
        orbit_decomposition=format_orbit_decomposition(orbit_sizes),
        invariant_dims=e,
        equations=E,
        design_equations=E,
        norm_equations=K,
        square_system_size=D,
        unknowns=V,
        fixed=V - D,
        fixed_coords=fixed_coords,
        precision_bits=PREC_BITS,
        box_radius="2^-200",
        contraction=float(contr.upper()),
        preconditioned_residual=resid.str(5),
        krawczyk_relative_radius=float(rel_rad.upper()),
        krawczyk_pass=ok,
        distinct_pass=sep,
        max_abs_inner_product=float(mx.mid()),
        min_chord_distance=round(float(min_chord.mid()), 10),
        max_shift_from_float_witness=shift,
        seconds=round(time.time() - t0, 1),
        centers_u=centers_str,
    )
    print(
        {
            k: v
            for k, v in rep.items()
            if k not in ("centers_u", "fixed_coords", "orbit_sizes")
        }
    )
    if not (ok and sep):
        print("RESULT: REJECTED")
        return 1
    if outpath:
        pts_all = [
            [[g[i][0] * y[0] + g[i][1] * y[1] + g[i][2] * y[2] + g[i][3] * y[3] for i in range(4)] for g in mats]
            for y in (lift(a, u) for a, u in enumerate(X_dec))
        ]

        def coset(a):
            if len(ST[a][0]) == 1:
                return range(G)
            keep = []
            pts = [[float(c) for c in p] for p in pts_all[a]]
            for i, p in enumerate(pts):
                if all(abs(abs(sum(u * v for u, v in zip(p, pts[k]))) - 1) > 1e-9 for k in keep):
                    keep.append(i)
            assert len(keep) * len(ST[a][0]) == G
            return keep

        rep["points_mod_sign"] = [
            [c.str(POINT_DIGITS, radius=False) for c in pts_all[a][i]]
            for a in range(K)
            for i in coset(a)
        ]
        assert len(rep["points_mod_sign"]) == M
        with open(outpath, "w") as fo:
            json.dump(rep, fo)
    print("RESULT: CERTIFIED t=%d N=%d" % (2 * n + 1, 2 * M))
    return 0


if __name__ == "__main__":
    sys.exit(
        main(
            sys.argv[1],
            sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != "-" else None,
            float(sys.argv[3]) if len(sys.argv) > 3 else 0.0,
        )
    )
