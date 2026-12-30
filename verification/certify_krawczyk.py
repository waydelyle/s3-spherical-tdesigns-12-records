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
from decimal import Decimal, InvalidOperation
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

_FACTOR_RE = re.compile(r"^([CD])(\d+)$")
_DECIMAL_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")


def _require(cond, msg):
    if not cond:
        raise ValueError(msg)


def _reject_json_constant(token):
    raise ValueError("Disallowed JSON constant: %r" % (token,))


def _parse_strict_float(token):
    val = float(token)
    if not math.isfinite(val):
        raise ValueError("Non-finite JSON float: %r" % (token,))
    try:
        d = Decimal(token)
    except (InvalidOperation, ValueError) as exc:
        raise ValueError("Invalid JSON float: %r" % (token,)) from exc
    if not d.is_finite():
        raise ValueError("Non-finite JSON float: %r" % (token,))
    if not d.is_zero() and val == 0.0:
        raise ValueError("Underflowing JSON float literal: %r" % (token,))
    return val


def _unique_object_pairs(pairs):
    out = {}
    for key, val in pairs:
        if key in out:
            raise ValueError("Duplicate JSON key: %r" % (key,))
        out[key] = val
    return out


def _load_strict_json(path):
    with open(path, "r", encoding="utf-8") as fi:
        return json.load(
            fi,
            parse_constant=_reject_json_constant,
            parse_float=_parse_strict_float,
            object_pairs_hook=_unique_object_pairs,
        )


def _require_int(val, name, *, min_value=None, max_value=None):
    _require(not isinstance(val, bool) and isinstance(val, int), "%s must be an int" % name)
    if min_value is not None:
        _require(val >= min_value, "%s must be >= %d" % (name, min_value))
    if max_value is not None:
        _require(val <= max_value, "%s must be <= %d" % (name, max_value))
    return val


def _require_finite_float(val, name, *, min_value=None, max_value=None, strict_min=False, strict_max=False):
    _require(not isinstance(val, bool) and isinstance(val, (int, float)), "%s must be a finite number" % name)
    fval = float(val)
    _require(math.isfinite(fval), "%s must be finite" % name)
    if min_value is not None:
        if min_value >= 0.0:
            _require(math.copysign(1.0, fval) > 0.0, "%s must not be negative (including -0.0)" % name)
        _require(fval > min_value if strict_min else fval >= min_value, "%s out of lower bound" % name)
    if max_value is not None:
        _require(fval < max_value if strict_max else fval <= max_value, "%s out of upper bound" % name)
    return fval


def _require_finite_arb(val, name):
    _require(isinstance(val, arb) and val.is_finite(), "%s must be a finite Arb ball" % name)
    return val


def _mat_is_finite(M):
    return all(M[i, j].is_finite() for i in range(M.nrows()) for j in range(M.ncols()))


def _require_finite_mat(M, name):
    _require(_mat_is_finite(M), "%s contains non-finite Arb entries" % name)
    return M


def _parse_witness_coord(val, name):
    _require(not isinstance(val, bool), "%s must not be a bool" % name)
    if isinstance(val, (int, float)):
        fval = float(val)
        _require(math.isfinite(fval), "%s must be finite" % name)
        return _require_finite_arb(arb(fval), name)
    if isinstance(val, str):
        _require(_DECIMAL_RE.fullmatch(val) is not None, "%s is not a valid finite decimal string: %r" % (name, val))
        try:
            fval = float(val)
        except OverflowError as exc:
            raise ValueError("%s overflows finite float range: %r" % (name, val)) from exc
        _require(math.isfinite(fval), "%s must be finite: %r" % (name, val))
        return _require_finite_arb(arb(val), name)
    raise ValueError("%s must be a finite numeric coordinate" % name)


def _validate_witness(W):
    _require(isinstance(W, dict), "witness JSON root must be an object")
    for key in ("n", "t", "N", "order", "group", "reps"):
        _require(key in W, "witness missing required field %r" % (key,))
    n = _require_int(W["n"], "n", min_value=1)
    t_val = _require_int(W["t"], "t", min_value=3)
    _require(t_val == 2 * n + 1, "witness t must equal 2*n + 1")
    N_val = _require_int(W["N"], "N", min_value=2)
    _require(N_val % 2 == 0, "witness N must be an even positive integer")
    order = _require_int(W["order"], "order", min_value=1)
    reps_raw = W["reps"]
    _require(isinstance(reps_raw, list) and len(reps_raw) > 0, "witness reps must be a non-empty list")
    X = []
    for a, p in enumerate(reps_raw):
        _require(isinstance(p, list) and len(p) == 4, "witness reps[%d] must be a 4-element list" % a)
        vec = [_parse_witness_coord(c, "reps[%d][%d]" % (a, j)) for j, c in enumerate(p)]
        nrm = sum((c * c for c in vec), arb(0)).sqrt()
        _require(nrm.is_finite() and bool(nrm > arb("0.1")), "witness reps[%d] has degenerate norm" % a)
        X.append(vec)
    return n, t_val, N_val, order, W["group"], X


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
    _require(isinstance(name, str), "group factor name must be a string")
    m = _FACTOR_RE.fullmatch(name)
    _require(m is not None, "invalid group factor name: %r" % (name,))
    n = int(m[2])
    _require(n >= 1, "group factor order must be >= 1: %r" % (name,))
    out = []
    for k in range(n):
        out.append((cis(k, n), k, 0))
        if m[1] == "D":
            out.append((qmul(cis(k, n), (arb(0), arb(1), arb(0), arb(0))), k, 1))
    return out


def build(spec):
    _require(isinstance(spec, dict), "group spec must be a dict")
    for key in ("L", "R", "m", "chiL", "chiR"):
        _require(key in spec, "group spec missing key %r" % (key,))
    L, R = spec["L"], spec["R"]
    m = _require_int(spec["m"], "group.m", min_value=1)
    cl, cr = spec["chiL"], spec["chiR"]
    for nm, c, cname in ((L, cl, "chiL"), (R, cr, "chiR")):
        _require(isinstance(nm, str), "group factor must be a string")
        match = _FACTOR_RE.fullmatch(nm)
        _require(match is not None, "invalid group factor %r" % (nm,))
        n = int(match.group(2))
        _require(n >= 1, "group factor order must be >= 1")
        _require(isinstance(c, list) and len(c) == 2, "group.%s must be a 2-element list" % cname)
        c0 = _require_int(c[0], "group.%s[0]" % cname)
        c1 = _require_int(c[1], "group.%s[1]" % cname)
        _require((n * c0) % m == 0, "character condition (n * c[0]) %% m == 0 violated for %s" % nm)
        if match.group(1) == "D":
            _require(
                (2 * c1) % m == 0 and (2 * c0) % m == 0,
                "dihedral character condition violated for %s" % nm,
            )
    els = []
    for l, k, f in factor(L):
        for r, k2, f2 in factor(R):
            if (cl[0] * k + cl[1] * f - cr[0] * k2 - cr[1] * f2) % m == 0:
                els.append((l, r))
    _require(len(els) > 0, "group specification produced empty element list")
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
    _require(isinstance(els, list) and len(els) > 0, "els must be a non-empty list")
    n = _require_int(n, "n", min_value=1)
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
        _require_finite_arb(v, "character average dims[%d]" % k)
        z = v.unique_fmpz()
        _require(
            z is not None and v.rad().is_finite() and bool(v.rad() < arb("1e-30")),
            "character average dims[%d] did not enclose a unique integer" % k,
        )
        zi = int(z)
        _require(zi >= 0, "invariant dimension dims[%d] must be non-negative" % k)
        out.append(zi)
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
    _require(len(x) == 4, "stratum point must have length 4")
    for idx_c, c in enumerate(x):
        _require_finite_arb(c, "stratum point[%d]" % idx_c)
    I4 = [[arb(int(i == j)) for j in range(4)] for i in range(4)]
    X = [float(c) for c in x]
    _require(all(math.isfinite(c) for c in X), "stratum point has non-finite float coordinates")
    F = [[[float(c) for c in r] for r in g] for g in mats]
    ip = [sum(X[i] * sum(g[i][j] * X[j] for j in range(4)) for i in range(4)) for g in F]
    _require(all(math.isfinite(v) for v in ip), "non-finite inner product in stratum detection")
    S = [i for i, v in enumerate(ip) if abs(abs(v) - 1) < tol]
    if len(S) == 1:
        _require(S == [0], "free point stabilizer must be identity [0], got %r" % (S,))
        return S, I4
    _require(len(S) > 1 and S[0] == 0, "stabilizer must contain identity element 0")
    for i in S[1:]:
        e = 1 if ip[i] > 0 else -1
        A = arb_mat(mats[i]) * e
        _require_finite_mat(A, "stratum generator matrix")
        Pw = [arb_mat(I4)]
        idx = {0}
        while True:
            B = Pw[-1] * A
            _require_finite_mat(B, "stratum generator power")
            hit = [
                j
                for j in range(len(mats))
                if all(B[a, b].overlaps(mats[j][a][b]) for a in range(4) for b in range(4))
                or all((-B[a, b]).overlaps(mats[j][a][b]) for a in range(4) for b in range(4))
            ]
            _require(len(hit) == 1, "stratum power did not match a unique group element")
            if hit[0] == 0:
                _require(B[0, 0].is_finite() and bool(B[0, 0] > 0), "stabilizer generator closed to -I instead of +I")
                break
            idx.add(hit[0])
            Pw.append(B)
        if idx != set(S):
            continue
        P = sum(Pw[1:], Pw[0]) / len(Pw)
        _require_finite_mat(P, "stratum projector")
        tr_arb = sum((P[a, a] for a in range(4)), arb(0))
        _require_finite_arb(tr_arb, "stratum projector trace")
        tr = tr_arb.unique_fmpz()
        _require(
            tr is not None and tr_arb.rad().is_finite() and bool(tr_arb.rad() < arb("1e-30")) and int(tr) == 2,
            "stratum projector trace must enclose unique integer 2",
        )
        cols = sorted(range(4), key=lambda c: -float(P[c, c].mid()))
        b1 = [P[a, cols[0]] for a in range(4)]
        n1 = sum((c * c for c in b1), arb(0)).sqrt()
        _require(n1.is_finite() and bool(n1 > arb("0.1")), "degenerate first stratum basis vector")
        b1 = [c / n1 for c in b1]
        for c in cols[1:]:
            v = [P[a, c] for a in range(4)]
            d = sum((v[a] * b1[a] for a in range(4)), arb(0))
            v = [v[a] - d * b1[a] for a in range(4)]
            nn = sum((z * z for z in v), arb(0)).sqrt()
            if nn.is_finite() and bool(nn > arb("0.1")):
                basis = [[b1[a], v[a] / nn] for a in range(4)]
                for a in range(4):
                    for j in range(2):
                        _require_finite_arb(basis[a][j], "stratum basis[%d][%d]" % (a, j))
                return S, basis
    raise ValueError("stratum not resolved")


def validate_witness(W):
    """Validate witness schema, group order, strata, and orbit cardinality consistency."""
    n, t_val, N_val, order, group_spec, X = _validate_witness(W)
    els = build(group_spec)
    G = len(els)
    _require(G == order, "group order mismatch: built %d != witness order %d" % (G, order))
    mats = [matrix(l, r) for l, r in els]
    ST = [stratum(x, mats) for x in X]
    for a, (q, _) in enumerate(ST):
        _require(len(q) >= 1 and G % len(q) == 0, "stabilizer order does not divide group order for orbit %d" % a)
    orbit_sizes = [G // len(q) for q, _ in ST]
    M = sum(orbit_sizes)
    _require(2 * M == N_val and 2 * n + 1 == t_val, "witness N or t inconsistent with orbit decomposition")
    return n, t_val, N_val, order, group_spec, X, els, mats, ST, orbit_sizes, M


def main(path, outpath, corrupt=0.0):
    t0 = time.time()
    _require(isinstance(path, str) and len(path) > 0, "witness path must be a non-empty string")
    _require(outpath is None or (isinstance(outpath, str) and len(outpath) > 0), "outpath must be None or non-empty string")
    corrupt = _require_finite_float(corrupt, "corrupt")

    W = _load_strict_json(path)
    n, t_val, N_val, order, group_spec, X, els, mats, ST, orbit_sizes, M = validate_witness(W)

    G = len(els)
    e = dims(els, n)
    E = sum(e[1:])
    _require(e[0] == 1, "trivial harmonic dimension e[0] must equal 1")

    K = len(X)
    Bs = [b for _, b in ST]
    dm = [len(b[0]) for b in Bs]
    off = [sum(dm[:a]) for a in range(K)]
    wt = [arb(1) / len(q) for q, _ in ST]
    X = [
        [sum((Bs[a][i][j] * X[a][i] for i in range(4)), arb(0)).mid() for j in range(dm[a])]
        for a in range(K)
    ]
    X0 = X
    lift = lambda a, u: [sum((Bs[a][i][j] * u[j] for j in range(dm[a])), arb(0)) for i in range(4)]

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
            if det.is_finite() and not det.contains(0):
                break
        else:
            raise ValueError("pole independence not proved")
        P = mid(Gm.inv())
        _require_finite_mat(P, "Gram inverse P")
        pdet = P.det()
        _require(pdet.is_finite() and not pdet.contains(0), "Gram inverse P is singular or non-finite")
        eqs.append((k, rows, P))

    D = E + K
    V = sum(dm)
    _require(V >= D, "underdetermined check failed: unknowns %d < equations %d" % (V, D))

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
        _require_finite_mat(F, "Newton residual F")
        _require_finite_mat(J, "Newton Jacobian J")
        nrm = max(abs(float(F[i, 0])) for i in range(D))
        _require(math.isfinite(nrm), "non-finite Newton residual norm")
        if nrm < 1e-90:
            break
        S = J * J.transpose()
        st = J.transpose() * S.solve(F)
        _require_finite_mat(st, "Newton step")
        X = [[(X[a][j] - st[off[a] + j, 0]).mid() for j in range(dm[a])] for a in range(K)]

    shift = max(abs(float(X[a][j] - X0[a][j])) for a in range(K) for j in range(dm[a]))
    shift = _require_finite_float(shift, "max_shift_from_float_witness", min_value=0.0)
    if corrupt:
        X[0] = [X[0][0] + arb(corrupt)] + X[0][1:]

    # Round centers to exact 75-digit decimal strings and certify directly at these serialized centers
    for a, u in enumerate(X):
        for j, c in enumerate(u):
            _require_finite_arb(c, "refined center X[%d][%d]" % (a, j))
    centers_str = [[c.str(CENTER_DIGITS, radius=False) for c in u] for u in X]
    for a, u in enumerate(centers_str):
        for j, s_c in enumerate(u):
            _require(_DECIMAL_RE.fullmatch(s_c) is not None, "non-decimal center string at [%d][%d]" % (a, j))
    X_dec = [[_require_finite_arb(arb(s), "center X_dec[%d][%d]" % (a, j)) for j, s in enumerate(u)] for a, u in enumerate(centers_str)]

    F, J = system(X_dec)
    _require_finite_mat(F, "certified center residual F")
    _require_finite_mat(J, "certified center Jacobian J")
    A = [[float(J[i, j]) for j in range(V)] for i in range(D)]
    for i in range(D):
        _require(all(math.isfinite(v) for v in A[i]), "non-finite float entry in Jacobian row %d" % i)
    free = list(range(V))
    piv = []
    rowsleft = list(range(D))
    for _ in range(D):
        bi, bj, b = -1, -1, 0.0
        for i in rowsleft:
            for j in free:
                if abs(A[i][j]) > b:
                    b, bi, bj = abs(A[i][j]), i, j
        _require(math.isfinite(b) and b > 1e-9, "rank deficient")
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
    _require(len(piv) == D and len(fixed_coords) == V - D, "pivot partition size mismatch")

    R = arb(2) ** (-200)
    Js = arb_mat([[J[i, j] for j in piv] for i in range(D)])
    _require_finite_mat(Js, "Js")
    js_det = Js.det()
    _require(js_det.is_finite() and not js_det.contains(0), "square Jacobian Js is singular or non-finite")
    Yp = mid(mid(Js).inv())
    _require_finite_mat(Yp, "preconditioner Yp")
    ball = lambda c: c + arb(0, R)
    box = [[ball(X_dec[a][j]) if off[a] + j in piv else X_dec[a][j] for j in range(dm[a])] for a in range(K)]
    _, Jb = system(box)
    Jb = arb_mat([[Jb[i, j] for j in piv] for i in range(D)])
    if _mat_is_finite(Jb):
        C = arb_mat([[arb(1) if i == j else arb(0) for j in range(D)] for i in range(D)]) - Yp * Jb
        contr = max(sum((abs(C[i, j]).upper() for j in range(D)), arb(0)) for i in range(D))
        yf = Yp * F
        resid = max(abs(yf[i, 0]).upper() for i in range(D))
        rel_rad = (resid + contr * R) / R
        ok = (
            _mat_is_finite(C)
            and _mat_is_finite(yf)
            and contr.is_finite()
            and contr.upper().is_finite()
            and resid.is_finite()
            and resid.upper().is_finite()
            and rel_rad.is_finite()
            and rel_rad.upper().is_finite()
            and bool(contr >= 0)
            and bool(contr < 1)
            and bool(resid >= 0)
            and bool(resid + contr * R < R)
            and bool(rel_rad >= 0)
            and bool(rel_rad < 1)
        )
    else:
        contr = arb("inf")
        resid = arb("inf")
        rel_rad = arb("inf")
        ok = False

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
                if not d.is_finite() or not bool(d < 1 - arb("1e-9")):
                    sep = False
                elif d.mid() > mx.mid():
                    mx = d
    if mx.is_finite() and bool(mx < 1):
        min_chord = (arb(2) - arb(2) * mx).sqrt()
    else:
        min_chord = arb(0)
        sep = False

    contr_f = float(contr.upper()) if contr.is_finite() and contr.upper().is_finite() else float("inf")
    rel_rad_f = float(rel_rad.upper()) if rel_rad.is_finite() and rel_rad.upper().is_finite() else float("inf")
    mx_f = float(mx.mid()) if mx.is_finite() else float("inf")
    min_chord_f = round(float(min_chord.mid()), 10) if min_chord.is_finite() else 0.0

    rep = dict(
        t=2 * n + 1,
        N=2 * M,
        L_so3=n,
        M_so3=M,
        group=group_spec,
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
        contraction=contr_f,
        preconditioned_residual=resid.str(5),
        krawczyk_relative_radius=rel_rad_f,
        krawczyk_pass=ok,
        distinct_pass=sep,
        max_abs_inner_product=mx_f,
        min_chord_distance=min_chord_f,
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

    # Strict validation of all exported bounds and reported counts before certification
    _require_finite_float(rep["contraction"], "contraction", min_value=0.0, max_value=1.0, strict_max=True)
    _require_finite_float(
        rep["krawczyk_relative_radius"], "krawczyk_relative_radius", min_value=0.0, max_value=1.0, strict_max=True
    )
    _require_finite_float(
        rep["max_abs_inner_product"], "max_abs_inner_product", min_value=0.0, max_value=1.0, strict_max=True
    )
    _require_finite_float(
        rep["min_chord_distance"], "min_chord_distance", min_value=0.0, max_value=2.0, strict_min=True
    )
    _require_finite_float(rep["max_shift_from_float_witness"], "max_shift_from_float_witness", min_value=0.0)
    _require_finite_float(rep["seconds"], "seconds", min_value=0.0)
    _require(rep["krawczyk_pass"] is True and rep["distinct_pass"] is True, "certificate pass flags must be True")
    _require(sum(rep["orbit_sizes"]) == M and len(rep["orbit_sizes"]) == K, "orbit_sizes mismatch")
    _require(len(rep["centers_u"]) == K and sum(len(u) for u in rep["centers_u"]) == V, "centers_u size mismatch")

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
            _require(len(keep) * len(ST[a][0]) == G, "coset decomposition count mismatch for orbit %d" % a)
            return keep

        rep["points_mod_sign"] = [
            [c.str(POINT_DIGITS, radius=False) for c in pts_all[a][i]]
            for a in range(K)
            for i in coset(a)
        ]
        _require(len(rep["points_mod_sign"]) == M, "expanded point count mismatch: %d != %d" % (len(rep["points_mod_sign"]), M))
        for idx_p, pt in enumerate(rep["points_mod_sign"]):
            _require(len(pt) == 4, "expanded point %d does not have 4 coordinates" % idx_p)
            for j, s_p in enumerate(pt):
                _require(_DECIMAL_RE.fullmatch(s_p) is not None, "non-decimal exported point coord [%d][%d]" % (idx_p, j))
        with open(outpath, "w", encoding="utf-8") as fo:
            json.dump(rep, fo, allow_nan=False)
    print("RESULT: CERTIFIED t=%d N=%d" % (2 * n + 1, 2 * M))
    return 0


def _parse_cli_corrupt(raw):
    val = float(raw)
    _require(math.isfinite(val), "corrupt CLI argument must be finite")
    return val


if __name__ == "__main__":
    _require(len(sys.argv) >= 2, "Usage: certify_krawczyk.py witness.json [out.json|-] [corrupt]")
    sys.exit(
        main(
            sys.argv[1],
            sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != "-" else None,
            _parse_cli_corrupt(sys.argv[3]) if len(sys.argv) > 3 else 0.0,
        )
    )
