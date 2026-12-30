#!/usr/bin/env python3
"""Secondary standalone residual verifier: Python standard library only, zero shared code.

Knows nothing about the Arb Krawczyk certifiers or external numerical libraries.
Reads the explicit 60-digit points (one per antipodal pair) and serialized certificate metadata
from a JSON certificate and checks:
  1. Strict JSON parsing (rejecting NaN, Infinity, -Infinity, non-finite floats, and duplicate keys)
     and strict schema, group/character, orbit/center, Krawczyk-bound, and separation validation.
  2. Norm check in 220-bit fixed-point integer arithmetic (tolerance 2^-150, approx 7.01e-46).
  3. Pairwise separation check modulo sign using double-precision floating-point inner products
     (rejecting any pair with |x . y| > 1 - 1e-7), plus an exact fixed-point check on the closest pair
     and consistency against reported max_abs_inner_product and min_chord_distance.
  4. Direct evaluation of every degree-(t - 1) monomial moment in x1..x4 using 220-bit fixed-point
     integer truncation against the exact rational sphere average, with per-moment tolerance 2^-150
     (approx 7.01e-46). Lower even degrees follow by multiplying by powers of |x|^2 = 1; odd degrees
     vanish identically by antipodality.

Important accuracy note: this script performs fixed-point integer truncation without explicit
interval-radius propagation, and uses floating-point pairwise separation as a fast screening check.
It is a high-precision residual check on the serialized decimal points, complementing (and never
required by) the rigorous 384-bit Arb Krawczyk existence and separation proofs in
certify_krawczyk.py and certify_t13.py.
"""
from collections import Counter
from decimal import Decimal, InvalidOperation, localcontext
from fractions import Fraction
import json
import math
import os
import random
import re
import sys

B = 220
ONE = 1 << B
TOL = 1 << (B - 150)  # 2^-150 approx 7.01e-46

_DECIMAL_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")
_ARB_BALL_RE = re.compile(
    r"^\[\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*\+/-\s*"
    r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*\]$"
)
_BOX_RADIUS_RE = re.compile(r"^2\^-(\d+)$")
_GROUP_FACTOR_RE = re.compile(r"^([CD])(\d+)$")

_REDUCED_T13_CONSTRUCTION = "reduced_coordinate_twisted_fiber_octahedral_ansatz"
_REDUCED_T13_GROUP = {"L": "D4", "R": "C12", "m": 2, "chiL": [0, 1], "chiR": [1, 0]}

_CERT_METADATA_KEYS = frozenset(
    {
        "L_so3",
        "M_so3",
        "group",
        "order",
        "orbits",
        "orbit_sizes",
        "orbit_decomposition",
        "invariant_dims",
        "equations",
        "design_equations",
        "norm_equations",
        "square_system_size",
        "unknowns",
        "fixed",
        "fixed_coords",
        "precision_bits",
        "box_radius",
        "contraction",
        "preconditioned_residual",
        "krawczyk_relative_radius",
        "krawczyk_pass",
        "distinct_pass",
        "max_abs_inner_product",
        "min_chord_distance",
    }
)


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


def _loads_strict_json(text):
    return json.loads(
        text,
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


def _require_bool(val, name):
    _require(isinstance(val, bool), "%s must be a bool" % name)
    return val


def _require_str(val, name):
    _require(isinstance(val, str) and len(val) > 0, "%s must be a non-empty string" % name)
    return val


def _parse_decimal_coord(val, name):
    _require(not isinstance(val, bool), "%s must not be a bool" % name)
    if isinstance(val, int):
        frac = Fraction(val)
    elif isinstance(val, float):
        _require(math.isfinite(val), "%s must be finite" % name)
        frac = Fraction(val)
    elif isinstance(val, str):
        _require(_DECIMAL_RE.fullmatch(val) is not None, "%s is not a valid finite decimal string: %r" % (name, val))
        _require(len(val) <= 10000, "%s string too long" % name)
        try:
            fval = float(val)
        except OverflowError as exc:
            raise ValueError("%s overflows finite float range: %r" % (name, val)) from exc
        _require(math.isfinite(fval), "%s must be finite: %r" % (name, val))
        try:
            d = Decimal(val)
        except (InvalidOperation, ValueError) as exc:
            raise ValueError("%s is not a valid finite decimal: %r" % (name, val)) from exc
        _require(d.is_finite(), "%s must be finite: %r" % (name, val))
        _require(d == 0 or abs(d.adjusted()) <= 10000, "%s exponent out of supported range: %r" % (name, val))
        frac = Fraction(val)
    else:
        raise ValueError("%s must be a numeric coordinate" % name)
    try:
        fcheck = float(frac)
    except OverflowError as exc:
        raise ValueError("%s overflows finite float range" % name) from exc
    _require(math.isfinite(fcheck), "%s must be finite" % name)
    return frac


def _parse_exact_decimal(val, name):
    s = _require_str(val, name)
    _require(len(s) <= 10000, "%s string too long" % name)
    _require(_DECIMAL_RE.fullmatch(s) is not None, "%s is not a valid finite decimal string: %r" % (name, s))
    try:
        fval = float(s)
    except OverflowError as exc:
        raise ValueError("%s overflows finite float range: %r" % (name, s)) from exc
    _require(math.isfinite(fval), "%s must be finite: %r" % (name, s))
    try:
        d = Decimal(s)
    except (InvalidOperation, ValueError) as exc:
        raise ValueError("%s is not a valid finite decimal: %r" % (name, s)) from exc
    _require(d.is_finite(), "%s must be finite: %r" % (name, s))
    _require(d == 0 or abs(d.adjusted()) <= 10000, "%s exponent out of supported range: %r" % (name, s))
    return d


def _parse_nonneg_decimal(token, name):
    _require(_DECIMAL_RE.fullmatch(token) is not None, "%s is not a valid finite non-negative decimal: %r" % (name, token))
    _require(not token.startswith("-"), "%s must be finite and >= 0 (no negative sign): %r" % (name, token))
    try:
        with localcontext() as ctx:
            ctx.prec = 150
            d = Decimal(token)
    except (InvalidOperation, ValueError) as exc:
        raise ValueError("%s is not a valid finite decimal: %r" % (name, token)) from exc
    _require(d.is_finite() and not d.is_signed(), "%s must be finite and >= 0: %r" % (name, token))
    _require(d == 0 or abs(d.adjusted()) <= 100000, "%s exponent out of supported range: %r" % (name, token))
    return d


def _parse_residual_str(val, name):
    s = _require_str(val, name)
    m_ball = _ARB_BALL_RE.fullmatch(s)
    if m_ball is not None:
        mid_d = _parse_nonneg_decimal(m_ball.group(1), "%s midpoint" % name)
        rad_d = _parse_nonneg_decimal(m_ball.group(2), "%s radius" % name)
        return mid_d, rad_d
    if _DECIMAL_RE.fullmatch(s) is not None:
        mid_d = _parse_nonneg_decimal(s, name)
        return mid_d, Decimal(0)
    raise ValueError("%s is not a valid finite non-negative residual string: %r" % (name, s))


def _qmul_float(a, b):
    return (
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    )


def _qmul_dec(a, b):
    return (
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    )


def _factor_float(kind, n_fac):
    out = []
    for k in range(n_fac):
        ang = math.pi * k / n_fac
        q = (math.cos(ang), 0.0, 0.0, math.sin(ang))
        out.append((q, k, 0))
        if kind == "D":
            out.append((_qmul_float(q, (0.0, 1.0, 0.0, 0.0)), k, 1))
    return out


def _validate_and_build_group(spec):
    _require(isinstance(spec, dict), "group must be a dict")
    for key in ("L", "R", "m", "chiL", "chiR"):
        _require(key in spec, "group missing key %r" % (key,))
    m = _require_int(spec["m"], "group.m", min_value=1)
    parsed = {}
    for factor_key, chi_key in (("L", "chiL"), ("R", "chiR")):
        fname = _require_str(spec[factor_key], "group.%s" % factor_key)
        match = _GROUP_FACTOR_RE.fullmatch(fname)
        _require(match is not None, "invalid group factor %r" % (fname,))
        kind = match.group(1)
        n_fac = int(match.group(2))
        _require(1 <= n_fac <= 10000, "group factor order out of supported range: %r" % (fname,))
        chi = spec[chi_key]
        _require(isinstance(chi, list) and len(chi) == 2, "group.%s must be a 2-element list" % chi_key)
        c0 = _require_int(chi[0], "group.%s[0]" % chi_key)
        c1 = _require_int(chi[1], "group.%s[1]" % chi_key)
        _require((n_fac * c0) % m == 0, "group.%s character condition violated" % chi_key)
        if kind == "D":
            _require((2 * c1) % m == 0 and (2 * c0) % m == 0, "dihedral character condition violated")
        parsed[factor_key] = (kind, n_fac, c0, c1)

    kindL, nL, cL0, cL1 = parsed["L"]
    kindR, nR, cR0, cR1 = parsed["R"]
    fL = _factor_float(kindL, nL)
    fR = _factor_float(kindR, nR)
    els = []
    for lq, kL, flipL in fL:
        for rq, kR, flipR in fR:
            if (cL0 * kL + cL1 * flipL - cR0 * kR - cR1 * flipR) % m == 0:
                els.append((lq, rq, kL, flipL, kR, flipR))
    _require(len(els) > 0, "group specification produced empty element list")
    return els, nL, nR


def _chi_sequence(n_fac, rot, flip, L_so3):
    if flip:
        return [1.0 if k % 2 == 0 else -1.0 for k in range(L_so3 + 1)]
    theta = 2.0 * math.pi * rot / n_fac
    out = [1.0]
    acc = 1.0
    for k in range(1, L_so3 + 1):
        acc += 2.0 * math.cos(k * theta)
        out.append(acc)
    return out


def _compute_invariant_dims(els, nL, nR, L_so3):
    G = len(els)
    tot = [0.0] * (L_so3 + 1)
    for _, _, kL, flipL, kR, flipR in els:
        a = _chi_sequence(nL, kL, flipL, L_so3)
        b = _chi_sequence(nR, kR, flipR, L_so3)
        for k in range(L_so3 + 1):
            tot[k] += a[k] * b[k]
    dims = []
    for k in range(L_so3 + 1):
        avg = tot[k] / G
        r = round(avg)
        _require(abs(avg - r) < 1e-7 and r >= 0, "character average did not converge to non-negative integer at k=%d" % k)
        dims.append(r)
    return dims


def _compute_octahedral_invariant_dims(L_so3):
    # Exact character formula for the order-24 octahedral group O subset SO(3):
    # 1 identity (y=2), 6 90-deg rotations (y=0), 9 180-deg rotations (y=-2), 8 120-deg rotations (y=-1).
    out = []
    for k in range(L_so3 + 1):
        num = (
            (2 * k + 1)
            + 6 * (1, 1, -1, -1)[k % 4]
            + 9 * (1 if k % 2 == 0 else -1)
            + 8 * (1, 0, -1)[k % 3]
        )
        _require(num % 24 == 0 and num >= 0, "octahedral character sum not divisible by 24 at k=%d" % k)
        out.append(num // 24)
    return out


def _compute_d4_invariant_dims(L_so3):
    # D4 has 4 rotations (rot=0..3, flip=0) and 4 flips (rot=0..3, flip=1).
    tot = [0.0] * (L_so3 + 1)
    for rot in range(4):
        c0 = _chi_sequence(4, rot, 0, L_so3)
        c1 = _chi_sequence(4, rot, 1, L_so3)
        for k in range(L_so3 + 1):
            tot[k] += c0[k] + c1[k]
    dims = []
    for k in range(L_so3 + 1):
        avg = tot[k] / 8.0
        r = round(avg)
        _require(abs(avg - r) < 1e-7 and r >= 0, "D4 character average invalid at k=%d" % k)
        dims.append(r)
    return dims


def _matrix_float(l, r):
    rc = (r[0], -r[1], -r[2], -r[3])
    cols = []
    for j in range(4):
        e = [0.0, 0.0, 0.0, 0.0]
        e[j] = 1.0
        cols.append(_qmul_float(_qmul_float(l, tuple(e)), rc))
    return [[cols[j][i] for j in range(4)] for i in range(4)]


_PI_DEC_CACHE = None


def _atan_dec(x):
    x2 = x * x
    term = x
    total = x
    k = 1
    while True:
        term = -term * x2
        add = term / (2 * k + 1)
        new_total = total + add
        if new_total == total:
            break
        total = new_total
        k += 1
    return total


def _get_pi_dec():
    global _PI_DEC_CACHE
    if _PI_DEC_CACHE is None:
        with localcontext() as ctx:
            ctx.prec = 160
            _PI_DEC_CACHE = (
                Decimal(16) * _atan_dec(Decimal(1) / Decimal(5))
                - Decimal(4) * _atan_dec(Decimal(1) / Decimal(239))
            )
    return _PI_DEC_CACHE


def _cos_sin_dec(theta):
    halves = 0
    x = theta
    limit = Decimal("0.25")
    two = Decimal(2)
    while x > limit:
        x /= two
        halves += 1
    x2 = x * x
    c_term = Decimal(1)
    c = Decimal(1)
    k = 1
    while True:
        c_term = -c_term * x2 / ((2 * k - 1) * (2 * k))
        nc = c + c_term
        if nc == c:
            break
        c = nc
        k += 1
    s_term = x
    s = x
    k = 1
    while True:
        s_term = -s_term * x2 / ((2 * k) * (2 * k + 1))
        ns = s + s_term
        if ns == s:
            break
        s = ns
        k += 1
    for _ in range(halves):
        c, s = c * c - s * s, two * s * c
    return c, s


def _factor_elem_dec(rot_k, flip, n_fac, pi_d):
    ang = pi_d * Decimal(rot_k) / Decimal(n_fac)
    c, s = _cos_sin_dec(ang)
    zero = Decimal(0)
    q = (c, zero, zero, s)
    if flip:
        return _qmul_dec(q, (zero, Decimal(1), zero, zero))
    return q


def _element_matrix_dec(elem, nL, nR, pi_d):
    _, _, kL, flipL, kR, flipR = elem
    l = _factor_elem_dec(kL, flipL, nL, pi_d)
    r = _factor_elem_dec(kR, flipR, nR, pi_d)
    rc = (r[0], -r[1], -r[2], -r[3])
    zero = Decimal(0)
    one = Decimal(1)
    cols = []
    for j in range(4):
        e = [zero, zero, zero, zero]
        e[j] = one
        cols.append(_qmul_dec(_qmul_dec(l, tuple(e)), rc))
    return [[cols[j][i] for j in range(4)] for i in range(4)]


def _stratum_basis_dec(x_float, els, mats_float, nL, nR, tol=1e-7):
    ip = [sum(x_float[i] * sum(g[i][j] * x_float[j] for j in range(4)) for i in range(4)) for g in mats_float]
    S = [i for i, v in enumerate(ip) if abs(abs(v) - 1.0) < tol]
    if len(S) == 1:
        _require(S == [0], "free orbit stabilizer must be identity [0], got %r" % (S,))
        return S, None
    _require(len(S) > 1 and S[0] == 0, "stabilizer must contain identity element 0")

    with localcontext() as ctx:
        ctx.prec = 160
        pi_d = _get_pi_dec()
        mats_S = {i: _element_matrix_dec(els[i], nL, nR, pi_d) for i in S}

        def mmul(A, B_mat):
            return [[sum(A[i][k] * B_mat[k][j] for k in range(4)) for j in range(4)] for i in range(4)]

        I4 = [[Decimal(1) if i == j else Decimal(0) for j in range(4)] for i in range(4)]
        match_tol = Decimal("1e-50")
        for i in S[1:]:
            e = Decimal(1) if ip[i] > 0.0 else Decimal(-1)
            A = [[e * mats_S[i][r][c] for c in range(4)] for r in range(4)]
            Pw = [I4]
            idx = {0}
            while True:
                B_mat = mmul(Pw[-1], A)
                hit = [
                    j
                    for j in S
                    if all(abs(B_mat[a][b] - mats_S[j][a][b]) < match_tol for a in range(4) for b in range(4))
                    or all(abs(B_mat[a][b] + mats_S[j][a][b]) < match_tol for a in range(4) for b in range(4))
                ]
                _require(len(hit) == 1, "stratum generator power did not match a unique group element")
                if hit[0] == 0:
                    _require(B_mat[0][0] > 0, "stabilizer generator closed to -I instead of +I")
                    break
                idx.add(hit[0])
                Pw.append(B_mat)
            if idx != set(S):
                continue
            P = [[sum(M[r][c] for M in Pw) / Decimal(len(Pw)) for c in range(4)] for r in range(4)]
            tr = sum(P[a][a] for a in range(4))
            _require(abs(tr - Decimal(2)) < match_tol, "stratum projector trace must equal 2")
            cols = sorted(range(4), key=lambda c: -float(P[c][c]))
            b1 = [P[a][cols[0]] for a in range(4)]
            n1 = sum(c * c for c in b1).sqrt()
            _require(n1 > Decimal("0.1"), "degenerate first stratum basis vector")
            b1 = [c / n1 for c in b1]
            for c in cols[1:]:
                v = [P[a][c] for a in range(4)]
                proj = sum(v[a] * b1[a] for a in range(4))
                v = [v[a] - proj * b1[a] for a in range(4)]
                nn = sum(z * z for z in v).sqrt()
                if nn > Decimal("0.1"):
                    return S, [[b1[a], v[a] / nn] for a in range(4)]
    raise ValueError("stratum basis not resolved")


def _apply_mat_float(M, x):
    return (
        M[0][0] * x[0] + M[0][1] * x[1] + M[0][2] * x[2] + M[0][3] * x[3],
        M[1][0] * x[0] + M[1][1] * x[1] + M[1][2] * x[2] + M[1][3] * x[3],
        M[2][0] * x[0] + M[2][1] * x[1] + M[2][2] * x[2] + M[2][3] * x[3],
        M[3][0] * x[0] + M[3][1] * x[1] + M[3][2] * x[2] + M[3][3] * x[3],
    )


def _dist_mod_sign(u, v):
    d_pos = math.sqrt(sum((u[k] - v[k]) ** 2 for k in range(4)))
    d_neg = math.sqrt(sum((u[k] + v[k]) ** 2 for k in range(4)))
    return min(d_pos, d_neg)


def _dist_mod_sign_dec(u, v):
    dp2 = sum((u[k] - v[k]) * (u[k] - v[k]) for k in range(4))
    dn2 = sum((u[k] + v[k]) * (u[k] + v[k]) for k in range(4))
    return min(dp2, dn2).sqrt()


def _check_box_unit_norm(coord_strs, global_indices, fixed_set, r_frac, label):
    lo_norm2 = Fraction(0)
    hi_norm2 = Fraction(0)
    for s_c, g_idx in zip(coord_strs, global_indices):
        c_f = Fraction(s_c)
        r_i = Fraction(0) if g_idx in fixed_set else r_frac
        a_c = abs(c_f)
        lo_c = a_c - r_i
        if lo_c < 0:
            lo_c = Fraction(0)
        hi_c = a_c + r_i
        lo_norm2 += lo_c * lo_c
        hi_norm2 += hi_c * hi_c
    _require(
        lo_norm2 <= 1 <= hi_norm2,
        "%s violates unit norm: box squared-norm interval does not contain 1" % label,
    )


def _match_center_high_prec(rep_dec, slice_float, slice_raw, center_tol_dec, label):
    rep_f = [float(c) for c in rep_dec]
    best_f = float("inf")
    best_idx = -1
    cand_indices = []
    for j, pt in enumerate(slice_float):
        dist = _dist_mod_sign(rep_f, pt)
        if dist < best_f:
            best_f = dist
            best_idx = j
        if dist <= 1e-9:
            cand_indices.append(j)
    _require(
        best_idx >= 0 and best_f <= 1e-9,
        "%s not found in points_mod_sign (min dist %.3e)" % (label, best_f),
    )
    best_dec = None
    for j in cand_indices:
        pt_dec = [_parse_exact_decimal(str(c) if not isinstance(c, str) else c, "points_mod_sign") for c in slice_raw[j]]
        d_dec = _dist_mod_sign_dec(rep_dec, pt_dec)
        if best_dec is None or d_dec < best_dec:
            best_dec = d_dec
    _require(
        best_dec is not None and best_dec <= center_tol_dec,
        "%s high-precision distance %.3e exceeds tolerance %.3e" % (label, best_dec, center_tol_dec),
    )


def _verify_orbit_closure(orbit_idx, rep_f, mats_float, slice_pts, expected_sz, order):
    unique_pts = []
    mults = []
    for M in mats_float:
        pt = _apply_mat_float(M, rep_f)
        p0 = abs(pt[0])
        matched = -1
        for idx_u, (u, u0) in enumerate(unique_pts):
            if abs(p0 - u0) <= 1e-7:
                dist = _dist_mod_sign(pt, u)
                if dist <= 1e-12:
                    _require(matched == -1, "orbit %d ambiguous duplicate during group expansion" % orbit_idx)
                    matched = idx_u
                else:
                    _require(
                        dist > 1e-7,
                        "orbit %d near-duplicate point during group expansion (dist %.3e)" % (orbit_idx, dist),
                    )
        if matched == -1:
            unique_pts.append((pt, p0))
            mults.append(1)
        else:
            mults[matched] += 1

    _require(
        len(unique_pts) == expected_sz,
        "orbit %d expanded group orbit size %d != orbit_sizes[%d] = %d"
        % (orbit_idx, len(unique_pts), orbit_idx, expected_sz),
    )
    expected_mult = order // expected_sz
    _require(
        all(m_cnt == expected_mult for m_cnt in mults),
        "orbit %d group-action stabilizer multiplicities inconsistent with %d" % (orbit_idx, expected_mult),
    )

    slice_indexed = [(pt, abs(pt[0])) for pt in slice_pts]
    used = [False] * expected_sz
    matched_count = 0
    for u, u0 in unique_pts:
        hit_idx = -1
        for j, (s_pt, s0) in enumerate(slice_indexed):
            if abs(u0 - s0) <= 1e-11:
                if _dist_mod_sign(u, s_pt) <= 1e-12:
                    _require(
                        hit_idx == -1,
                        "orbit %d group-action image matches multiple points in points_mod_sign slice" % orbit_idx,
                    )
                    hit_idx = j
        if hit_idx == -1:
            best_d = min(_dist_mod_sign(u, s_pt) for s_pt in slice_pts)
            raise ValueError(
                "orbit %d group-action image not found in points_mod_sign slice (min dist %.3e)"
                % (orbit_idx, best_d)
            )
        _require(
            not used[hit_idx],
            "orbit %d group-action images collide onto the same point in points_mod_sign slice" % orbit_idx,
        )
        used[hit_idx] = True
        matched_count += 1
    _require(matched_count == expected_sz, "orbit %d 1-to-1 group-action slice bijection failed" % orbit_idx)


def validate_certificate_metadata(d, point_count, *, pts_float=None, raw_pts=None, allow_minimal_fixture=False):
    """Validate certificate counts, structure, group/orbit linkage, and exported Krawczyk bounds."""
    _require(isinstance(d, dict), "certificate root must be a JSON object")
    t_cert = _require_int(d.get("t"), "t", min_value=1)
    _require(t_cert % 2 == 1, "t must be a positive odd integer")
    N_val = _require_int(d.get("N"), "N", min_value=2)
    _require(N_val % 2 == 0, "N must be a positive even integer")
    _require(2 * point_count == N_val, "count mismatch: 2 * len(points_mod_sign) != N")

    present_meta = _CERT_METADATA_KEYS.intersection(d.keys())
    if not present_meta and allow_minimal_fixture:
        _require(
            set(d.keys()) == {"t", "N", "points_mod_sign"},
            "minimal fixture must contain only t, N, and points_mod_sign",
        )
        return False

    for key in sorted(_CERT_METADATA_KEYS):
        _require(key in d, "certificate missing required metadata field %r" % (key,))

    L_so3 = _require_int(d["L_so3"], "L_so3", min_value=1)
    _require(2 * L_so3 + 1 == t_cert, "L_so3 inconsistent with t")
    M_so3 = _require_int(d["M_so3"], "M_so3", min_value=1)
    _require(M_so3 == point_count and 2 * M_so3 == N_val, "M_so3 inconsistent with N / point count")

    els, nL, nR = _validate_and_build_group(d["group"])
    computed_order = len(els)
    order = _require_int(d["order"], "order", min_value=1)
    _require(
        order == computed_order,
        "group order mismatch: certificate order %d != computed order %d" % (order, computed_order),
    )

    orbits = _require_int(d["orbits"], "orbits", min_value=1)
    orbit_sizes = d["orbit_sizes"]
    _require(isinstance(orbit_sizes, list) and len(orbit_sizes) == orbits, "orbit_sizes length mismatch")
    total_orb = 0
    for idx, sz in enumerate(orbit_sizes):
        s_i = _require_int(sz, "orbit_sizes[%d]" % idx, min_value=1)
        _require(order % s_i == 0, "orbit_sizes[%d] does not divide group order" % idx)
        total_orb += s_i
    _require(total_orb == M_so3, "sum(orbit_sizes) != M_so3")

    orb_decomp = _require_str(d["orbit_decomposition"], "orbit_decomposition")
    counts = Counter(orbit_sizes)
    expected_decomp = " + ".join("%d x %d" % (counts[sz], sz) for sz in sorted(counts, reverse=True))
    _require(
        orb_decomp == expected_decomp,
        "orbit_decomposition mismatch: got %r, expected %r" % (orb_decomp, expected_decomp),
    )

    inv_dims = d["invariant_dims"]
    _require(isinstance(inv_dims, list) and len(inv_dims) == L_so3 + 1, "invariant_dims length mismatch")
    for idx, dim in enumerate(inv_dims):
        _require_int(dim, "invariant_dims[%d]" % idx, min_value=0)
    _require(inv_dims[0] == 1, "invariant_dims[0] must equal 1")
    computed_inv_dims = _compute_invariant_dims(els, nL, nR, L_so3)
    _require(
        inv_dims == computed_inv_dims,
        "invariant_dims mismatch: got %r, computed %r" % (inv_dims, computed_inv_dims),
    )

    is_reduced_t13 = (
        "construction" in d
        or "invariant_dims_O" in d
        or "centers" in d
    )

    equations = _require_int(d["equations"], "equations", min_value=1)
    design_eq = _require_int(d["design_equations"], "design_equations", min_value=1)
    norm_eq = _require_int(d["norm_equations"], "norm_equations", min_value=1)
    sq_size = _require_int(d["square_system_size"], "square_system_size", min_value=1)
    unknowns = _require_int(d["unknowns"], "unknowns", min_value=1)
    fixed = _require_int(d["fixed"], "fixed", min_value=0)
    _require(equations == design_eq, "equations != design_equations")
    _require(norm_eq == orbits, "norm_equations != orbits")
    _require(sq_size == design_eq + norm_eq, "square_system_size != design_equations + norm_equations")
    _require(unknowns >= sq_size, "unknowns < square_system_size")
    _require(fixed == unknowns - sq_size, "fixed != unknowns - square_system_size")

    fixed_coords = d["fixed_coords"]
    _require(isinstance(fixed_coords, list) and len(fixed_coords) == fixed, "fixed_coords length mismatch")
    seen_fc = set()
    for idx, fc in enumerate(fixed_coords):
        fc_i = _require_int(fc, "fixed_coords[%d]" % idx, min_value=0, max_value=unknowns - 1)
        _require(fc_i not in seen_fc, "duplicate entry in fixed_coords")
        seen_fc.add(fc_i)

    _require_int(d["precision_bits"], "precision_bits", min_value=64)
    box_rad_str = _require_str(d["box_radius"], "box_radius")
    m_box = _BOX_RADIUS_RE.fullmatch(box_rad_str)
    _require(m_box is not None, "invalid box_radius: %r" % (box_rad_str,))
    box_exp = int(m_box.group(1))
    _require(1 <= box_exp <= 100000, "invalid box_radius: %r" % (box_rad_str,))
    R_frac = Fraction(1, 1 << box_exp)

    contr_f = _require_finite_float(d["contraction"], "contraction", min_value=0.0, max_value=1.0, strict_max=True)
    mid_d, rad_d = _parse_residual_str(d["preconditioned_residual"], "preconditioned_residual")
    rel_rad_f = _require_finite_float(
        d["krawczyk_relative_radius"], "krawczyk_relative_radius", min_value=0.0, max_value=1.0, strict_max=True
    )

    with localcontext() as ctx:
        ctx.prec = 150
        R = Decimal(2) ** (-box_exp)
        q_d = Decimal(str(contr_f))
        r_rep = Decimal(str(rel_rad_f))
        d_lower = mid_d - rad_d
        if d_lower < 0:
            d_lower = Decimal(0)
        d_upper = mid_d + rad_d
        _require(
            d_upper + q_d * R < R,
            "Krawczyk inclusion violated: preconditioned_residual upper bound + contraction * R >= R",
        )
        r_lower = d_lower / R + q_d
        r_upper = d_upper / R + q_d
        _require(r_upper < 1, "Krawczyk relative radius upper bound >= 1")
        _require(r_rep >= q_d, "krawczyk_relative_radius < contraction")
        if mid_d > 0 or rad_d > 0 or q_d > 0:
            _require(r_rep > 0, "krawczyk_relative_radius must be > 0 when residual or contraction is positive")
        if r_upper == 0:
            tol = Decimal(0)
        else:
            scale_f = max(abs(rel_rad_f), float(r_upper))
            ulp_r = Decimal(str(math.ulp(scale_f)))
            tol = Decimal(16) * ulp_r
        _require(
            r_lower - tol <= r_rep <= r_upper + tol,
            "krawczyk_relative_radius inconsistent with preconditioned_residual, box_radius, and contraction",
        )
    _require(box_exp == 200, "box_radius must be '2^-200', got %r" % (box_rad_str,))
    _require(d["precision_bits"] == 384, "precision_bits must be 384, got %r" % (d["precision_bits"],))

    if is_reduced_t13:
        _require(
            d.get("construction") == _REDUCED_T13_CONSTRUCTION,
            "unexpected reduced construction: %r" % (d.get("construction"),),
        )
        _require(t_cert == 13 and L_so3 == 6 and M_so3 == 144 and N_val == 288, "reduced octahedral ansatz only valid for t=13, N=288")
        _require(d["group"] == _REDUCED_T13_GROUP, "reduced octahedral ansatz requires D4 x C12 / Z2 group")
        _require(orbits == 3 and orbit_sizes == [48, 48, 48], "reduced octahedral ansatz requires 3 free orbits of size 48")
        _require("invariant_dims_O" in d, "reduced octahedral certificate missing invariant_dims_O")
        _require("centers" in d, "reduced octahedral certificate missing centers")
        _require("centers_u" not in d, "reduced octahedral certificate must not contain centers_u")

        inv_o = d["invariant_dims_O"]
        _require(isinstance(inv_o, list) and len(inv_o) == L_so3 + 1, "invariant_dims_O length mismatch")
        for idx, dim in enumerate(inv_o):
            _require_int(dim, "invariant_dims_O[%d]" % idx, min_value=0)
        expected_inv_o = _compute_octahedral_invariant_dims(L_so3)
        _require(
            inv_o == expected_inv_o,
            "invariant_dims_O mismatch: got %r, computed %r" % (inv_o, expected_inv_o),
        )
        eD = _compute_d4_invariant_dims(L_so3)
        expected_design_eq = sum(expected_inv_o[1:]) + sum(computed_inv_dims[k] - eD[k] for k in range(1, L_so3 + 1))
        _require(
            design_eq == expected_design_eq,
            "reduced design_equations mismatch: got %d, expected %d" % (design_eq, expected_design_eq),
        )
        _require(unknowns == 8, "reduced octahedral ansatz must have unknowns == 8")

        centers = d["centers"]
        _require(isinstance(centers, list) and len(centers) == unknowns, "centers length mismatch")
        c_dec = [_parse_exact_decimal(c_str, "centers[%d]" % idx) for idx, c_str in enumerate(centers)]
        _check_box_unit_norm(centers[0:4], (0, 1, 2, 3), seen_fc, R_frac, "centers[0:4]")
        _check_box_unit_norm(centers[4:6], (4, 5), seen_fc, R_frac, "centers[4:6]")
        _check_box_unit_norm(centers[6:8], (6, 7), seen_fc, R_frac, "centers[6:8]")
        with localcontext() as ctx:
            ctx.prec = 160
            center_tol_dec = Decimal("2e-60")
            if pts_float is not None:
                half = Decimal(1) / Decimal(2)
                g1 = (half, half, half, half)
                g2 = _qmul_dec(g1, g1)
                y_q = tuple(c_dec[:4])
                x1_dec = list(y_q)
                x2_dec = list(_qmul_dec(_qmul_dec(g1, y_q), (c_dec[4], Decimal(0), Decimal(0), c_dec[5])))
                x3_dec = list(_qmul_dec(_qmul_dec(g2, y_q), (c_dec[6], Decimal(0), Decimal(0), c_dec[7])))
                mats = [_matrix_float(l, r) for l, r, *_ in els]
                for a, rep_dec in enumerate((x1_dec, x2_dec, x3_dec)):
                    orb_slice = pts_float[48 * a : 48 * (a + 1)]
                    if raw_pts is not None:
                        _match_center_high_prec(
                            rep_dec,
                            orb_slice,
                            raw_pts[48 * a : 48 * (a + 1)],
                            center_tol_dec,
                            "reduced center orbit %d representative" % a,
                        )
                    else:
                        rep_f = [float(c) for c in rep_dec]
                        best_d = min(_dist_mod_sign(rep_f, pt) for pt in orb_slice)
                        _require(
                            best_d <= 1e-12,
                            "reduced center orbit %d representative not found in points_mod_sign (min dist %.3e)" % (a, best_d),
                        )
                    _verify_orbit_closure(a, [float(c) for c in rep_dec], mats, orb_slice, 48, order)
    else:
        _require("centers_u" in d, "certificate missing required centers_u")
        _require("centers" not in d and "invariant_dims_O" not in d, "generic certificate must not contain reduced t=13 fields")
        expected_design_eq = sum(computed_inv_dims[1:])
        _require(
            design_eq == expected_design_eq,
            "design_equations mismatch: got %d, expected sum(invariant_dims[1:]) = %d" % (design_eq, expected_design_eq),
        )
        centers_u = d["centers_u"]
        _require(isinstance(centers_u, list) and len(centers_u) == orbits, "centers_u length mismatch")
        total_u = 0
        parsed_u_dec = []
        for a, u in enumerate(centers_u):
            sz = orbit_sizes[a]
            expected_dof = 4 if sz == order else 2
            _require(
                isinstance(u, list) and len(u) == expected_dof,
                "centers_u[%d] length %s != expected %d for orbit_sizes[%d]=%d (order=%d)"
                % (a, len(u) if isinstance(u, list) else type(u).__name__, expected_dof, a, sz, order),
            )
            u_dec = [_parse_exact_decimal(c_str, "centers_u[%d][%d]" % (a, j)) for j, c_str in enumerate(u)]
            _check_box_unit_norm(u, range(total_u, total_u + len(u)), seen_fc, R_frac, "centers_u[%d]" % a)
            parsed_u_dec.append(u_dec)
            total_u += len(u)
        _require(total_u == unknowns, "sum of centers_u lengths != unknowns")

        if pts_float is not None:
            mats = [_matrix_float(l, r) for l, r, *_ in els]
            with localcontext() as ctx:
                ctx.prec = 160
                center_tol_dec = Decimal("2e-60")
                offset = 0
                for a, (u_dec, sz) in enumerate(zip(parsed_u_dec, orbit_sizes)):
                    pt0 = pts_float[offset]
                    orb_slice = pts_float[offset : offset + sz]
                    if sz == order:
                        u_f = [float(c) for c in u_dec]
                        S, _ = _stratum_basis_dec(u_f, els, mats, nL, nR)
                        _require(len(S) == 1, "centers_u[%d] declared free orbit but has nontrivial stabilizer" % a)
                        y_dec = u_dec
                    else:
                        S, basis_dec = _stratum_basis_dec(pt0, els, mats, nL, nR)
                        _require(
                            len(S) * sz == order,
                            "orbit %d stabilizer size %d inconsistent with orbit_sizes[%d]=%d and order=%d"
                            % (a, len(S), a, sz, order),
                        )
                        y_dec = [sum(basis_dec[i][j] * u_dec[j] for j in range(2)) for i in range(4)]
                    if raw_pts is not None:
                        _match_center_high_prec(
                            y_dec,
                            orb_slice,
                            raw_pts[offset : offset + sz],
                            center_tol_dec,
                            "centers_u[%d] lifted representative" % a,
                        )
                    else:
                        y_f_tmp = [float(c) for c in y_dec]
                        best_d = min(_dist_mod_sign(y_f_tmp, pt) for pt in orb_slice)
                        _require(
                            best_d <= 1e-12,
                            "centers_u[%d] lifted representative not found in points_mod_sign orbit slice (min dist %.3e)"
                            % (a, best_d),
                        )
                    _verify_orbit_closure(a, [float(c) for c in y_dec], mats, orb_slice, sz, order)
                    offset += sz

    _require(_require_bool(d["krawczyk_pass"], "krawczyk_pass") is True, "krawczyk_pass must be True")
    _require(_require_bool(d["distinct_pass"], "distinct_pass") is True, "distinct_pass must be True")
    rep_mx = _require_finite_float(
        d["max_abs_inner_product"], "max_abs_inner_product", min_value=0.0, max_value=1.0, strict_max=True
    )
    rep_chord = _require_finite_float(
        d["min_chord_distance"], "min_chord_distance", min_value=0.0, max_value=2.0, strict_min=True
    )
    expected_chord_from_rep = math.sqrt(max(0.0, 2.0 - 2.0 * rep_mx))
    _require(
        abs(rep_chord - expected_chord_from_rep) <= 1e-9,
        "min_chord_distance inconsistent with max_abs_inner_product",
    )

    if "max_shift_from_float_witness" in d:
        _require_finite_float(d["max_shift_from_float_witness"], "max_shift_from_float_witness", min_value=0.0)
    if "seconds" in d:
        _require_finite_float(d["seconds"], "seconds", min_value=0.0)

    return True


def _parse_points(raw_pts):
    _require(isinstance(raw_pts, list) and len(raw_pts) > 0, "points_mod_sign must be a non-empty list")
    P = []
    pts_float = []
    for idx, p in enumerate(raw_pts):
        _require(isinstance(p, list) and len(p) == 4, "points_mod_sign[%d] must be a 4-element list" % idx)
        row = []
        frow = []
        for j, c in enumerate(p):
            frac = _parse_decimal_coord(c, "points_mod_sign[%d][%d]" % (idx, j))
            row.append(int(frac * ONE))
            frow.append(float(frac))
        P.append(row)
        pts_float.append(frow)
    return P, pts_float


def validate_point_norms(P):
    """Verify every fixed-point vector in P has unit squared norm within 2^-150."""
    target = ONE << B
    norm_tol = target >> 150
    for idx, p in enumerate(P):
        _require(
            abs(sum(c * c for c in p) - target) <= norm_tol,
            "points_mod_sign[%d] violates unit norm" % idx,
        )


def validate_certificate(d, *, allow_minimal_fixture=False):
    """Validate a loaded certificate dict (structure, coordinates, metadata, bounds, and center linkage)."""
    _require(isinstance(d, dict), "certificate JSON root must be an object")
    t_cert = _require_int(d.get("t"), "t", min_value=1)
    _require(t_cert % 2 == 1, "t must be a positive odd integer")
    N_val = _require_int(d.get("N"), "N", min_value=2)
    _require(N_val % 2 == 0, "N must be a positive even integer")
    raw_pts = d.get("points_mod_sign")
    _require(isinstance(raw_pts, list) and len(raw_pts) > 0, "points_mod_sign must be a non-empty list")
    _require(2 * len(raw_pts) == N_val, "count mismatch: 2 * len(points_mod_sign) != N")
    P, pts_float = _parse_points(raw_pts)
    validate_point_norms(P)
    has_meta = validate_certificate_metadata(
        d,
        len(raw_pts),
        pts_float=pts_float,
        raw_pts=raw_pts,
        allow_minimal_fixture=allow_minimal_fixture,
    )
    return P, pts_float, has_meta


def run(path, corrupt=None, corrupt_mode="rotate", override_t=None, *, allow_minimal_fixture=False):
    d = _load_strict_json(path)
    _require(isinstance(d, dict), "certificate JSON root must be an object")

    t_cert = _require_int(d.get("t"), "t", min_value=1)
    _require(t_cert % 2 == 1, "t must be a positive odd integer")
    if override_t is not None:
        t = _require_int(override_t, "override_t", min_value=1)
        _require(t % 2 == 1, "override_t must be a positive odd integer")
    else:
        t = t_cert

    P, _, has_meta = validate_certificate(d, allow_minimal_fixture=allow_minimal_fixture)

    if corrupt is not None:
        corrupt_idx = _require_int(corrupt, "corrupt", min_value=0)
        idx = corrupt_idx % len(P)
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

    N_val = _require_int(d["N"], "N", min_value=2)
    _require(2 * len(P) == N_val, "count mismatch")

    for p in P:
        if abs(sum(c * c for c in p) - (ONE << B)) > (ONE << B) >> 150:
            return False, "norm violation"

    # Double-precision floating-point separation check modulo sign, plus fixed-point check on closest pair
    f = [[c / ONE for c in p] for p in P]
    for idx, q in enumerate(f):
        _require(all(math.isfinite(x) for x in q), "non-finite floating-point coordinate at index %d" % idx)
    mx = 0.0
    best_pair = (0, 1)
    _require(len(f) >= 2, "at least 2 points modulo sign are required")
    for i in range(len(f)):
        a, b, c, e = f[i]
        for j in range(i):
            q = f[j]
            s = abs(a * q[0] + b * q[1] + c * q[2] + e * q[3])
            _require(math.isfinite(s), "non-finite inner product")
            if s > mx:
                mx = s
                best_pair = (i, j)
    if mx > 1 - 1e-7:
        return False, "coincident points (max |x.y| = %.12f)" % mx
    ip_exact = abs(sum(P[best_pair[0]][k] * P[best_pair[1]][k] for k in range(4))) / (ONE * ONE)
    _require(math.isfinite(ip_exact), "non-finite fixed-point inner product")
    if ip_exact > 1 - 1e-7:
        return False, "coincident points (fixed-point max |x.y| = %.12f)" % ip_exact

    if has_meta and corrupt is None:
        rep_mx = float(d["max_abs_inner_product"])
        rep_chord = float(d["min_chord_distance"])
        expected_chord = math.sqrt(max(0.0, 2.0 - 2.0 * mx))
        _require(
            abs(rep_mx - mx) <= 1e-9,
            "max_abs_inner_product mismatch: reported %.12f != measured %.12f" % (rep_mx, mx),
        )
        _require(
            abs(rep_chord - expected_chord) <= 1e-9,
            "min_chord_distance mismatch: reported %.12f != measured %.12f" % (rep_chord, expected_chord),
        )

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

    expected_cnt = math.comb(deg + 3, 3)
    _require(cnt == expected_cnt, "monomial count mismatch: %d != %d" % (cnt, expected_cnt))
    worst_err = worst / ONE / M
    _require(math.isfinite(worst_err) and worst_err >= 0.0, "non-finite worst moment residual")

    return True, "%d monomials of degree %d, worst residual %.2e, max |x.y| %.6f" % (
        cnt,
        deg,
        worst_err,
        mx,
    )


def selftest():
    """Run -O-safe parser and validation selftests on hostile JSON inputs."""
    hostile_json = [
        ("NaN constant", '{"t": 11, "N": 4, "x": NaN, "points_mod_sign": []}'),
        ("Infinity constant", '{"t": 11, "N": 4, "x": Infinity, "points_mod_sign": []}'),
        ("-Infinity constant", '{"t": 11, "N": 4, "x": -Infinity, "points_mod_sign": []}'),
        ("1e999 float overflow", '{"t": 11, "N": 4, "x": 1e999, "points_mod_sign": []}'),
        ("1e-999 positive underflow", '{"t": 11, "N": 4, "x": 1e-999, "points_mod_sign": []}'),
        ("-1e-999 negative underflow", '{"t": 11, "N": 4, "x": -1e-999, "points_mod_sign": []}'),
        ("duplicate JSON key", '{"t": 11, "t": 13, "N": 4, "points_mod_sign": []}'),
    ]
    for label, payload in hostile_json:
        try:
            _loads_strict_json(payload)
        except ValueError:
            continue
        raise ValueError("selftest failed: %s was not rejected" % label)

    bad_objects = [
        ("bool t", {"t": True, "N": 4, "points_mod_sign": [["1", "0", "0", "0"], ["0", "1", "0", "0"]]}, True),
        ("bool N", {"t": 1, "N": True, "points_mod_sign": [["1", "0", "0", "0"]]}, True),
        ("count mismatch", {"t": 1, "N": 6, "points_mod_sign": [["1", "0", "0", "0"], ["0", "1", "0", "0"]]}, True),
        ("bool coord", {"t": 1, "N": 4, "points_mod_sign": [[True, "0", "0", "0"], ["0", "1", "0", "0"]]}, True),
        ("NaN string coord", {"t": 1, "N": 4, "points_mod_sign": [["NaN", "0", "0", "0"], ["0", "1", "0", "0"]]}, True),
        ("1e999 string coord", {"t": 1, "N": 4, "points_mod_sign": [["1e999", "0", "0", "0"], ["0", "1", "0", "0"]]}, True),
        ("stripped metadata default", {"t": 1, "N": 4, "points_mod_sign": [["1", "0", "0", "0"], ["0", "1", "0", "0"]]}, False),
    ]
    for label, obj, allow_min in bad_objects:
        try:
            validate_certificate(obj, allow_minimal_fixture=allow_min)
        except ValueError:
            continue
        raise ValueError("selftest failed: %s was not rejected" % label)

    bad_numeric = [
        ("negative zero raw float", lambda: _require_finite_float(_loads_strict_json('{"x": -0.0}')["x"], "x", min_value=0.0)),
        ("negative underflow residual", lambda: _parse_residual_str("-1e-999", "preconditioned_residual")),
        ("negative underflow ball", lambda: _parse_residual_str("[-1e-999 +/- 0]", "preconditioned_residual")),
        ("negative ball radius", lambda: _parse_residual_str("[0 +/- -1e-999]", "preconditioned_residual")),
    ]
    for label, fn in bad_numeric:
        try:
            fn()
        except ValueError:
            continue
        raise ValueError("selftest failed: %s was not rejected" % label)

    print(
        "SELFTEST PASS (%d hostile JSON + %d schema + %d numeric checks rejected)"
        % (len(hostile_json), len(bad_objects), len(bad_numeric))
    )
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--selftest":
        sys.exit(selftest())
    _require(len(sys.argv) >= 2, "Usage: verify_moments.py [--selftest | cert1.json ...]")
    all_ok = True
    for arg in sys.argv[1:]:
        ok, m = run(arg)
        print(os.path.basename(arg), "PASS" if ok else "FAIL", m)
        ok2, m2 = run(arg, corrupt=random.Random(1).randrange(10**6), corrupt_mode="rotate")
        print("  corrupted (1e-12 rot):", "PASS (BAD)" if ok2 else "REJECTED", m2)
        all_ok &= ok and (not ok2)
    sys.exit(0 if all_ok else 1)
