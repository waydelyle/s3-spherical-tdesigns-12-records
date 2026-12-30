#!/usr/bin/env python3
"""Hostile negative-control and positive-control suite for all 12 S^3 spherical t-designs.

Runs:
  1. Classical positive and negative controls on the 600-cell (t = 11 tight design on S^3, N = 120):
     - Unaltered t = 11 -> PASS
     - Corrupted 1e-12 rotation -> REJECTED
     - False strength claim t = 13 -> REJECTED
  2. Across ALL 12 certified designs in certificates/:
     - Unaltered design -> PASS
     - Single-point orthogonal rotation by 1e-12 rad -> REJECTED
     - Single-point norm scaling by 1 + 1e-12 -> REJECTED
     - Duplicate-point replacement -> REJECTED
     - False strength bump (t -> t + 2, testing degree t + 1 monomials) -> REJECTED
  3. Optional Krawczyk certifier negative controls (when python-flint is installed):
     - certify_t13.py with 1e-12 center perturbation -> REJECTED
     - certify_krawczyk.py on t = 21 with 1e-12 center perturbation -> REJECTED
  4. -O-safe parser, schema, bound, metadata-linkage, and witness hardening negative controls:
     - Pre-validates unmodified baseline seeds before mutating them.
     - Rejects NaN, Infinity, -Infinity, 1e999, negative underflow (-1e-999), duplicate JSON keys,
       bool injection, count mismatch, impossible Krawczyk residual/box/contraction/relative-radius
       bounds, separation mismatch, group/orbit/invariant-dim/center linkage violations, stripped
       metadata, and corrupted witnesses under python3 -B -O.
"""
import copy
import glob
import itertools
import json
import math
import os
import re
import sys
import tempfile
from decimal import Decimal, InvalidOperation, getcontext, localcontext

import verify_moments as V

getcontext().prec = 70

_CERT_RE = re.compile(r"^s3_t(\d+)_N(\d+)\.json$")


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


def _require_int(val, name, *, min_value=None):
    _require(not isinstance(val, bool) and isinstance(val, int), "%s must be an int" % name)
    if min_value is not None:
        _require(val >= min_value, "%s must be >= %d" % (name, min_value))
    return val


def _cert_sort_key(path):
    name = os.path.basename(path)
    match = _CERT_RE.fullmatch(name)
    _require(match is not None, "Unexpected certificate filename: %r" % (name,))
    return int(match.group(1)), int(match.group(2))


def write_tmp_json(obj):
    with tempfile.NamedTemporaryFile("w", suffix=".json", encoding="utf-8", delete=False) as fi:
        json.dump(obj, fi, allow_nan=False)
        return fi.name


def write_tmp_text(text):
    with tempfile.NamedTemporaryFile("w", suffix=".json", encoding="utf-8", delete=False) as fi:
        fi.write(text)
        return fi.name


def build_600_cell():
    phi = (1 + Decimal(5).sqrt()) / 2
    H = Decimal(1) / 2
    P = []
    for i in range(4):
        e = [Decimal(0)] * 4
        e[i] = Decimal(1)
        P.append(e)
    for s in itertools.product((1, -1), repeat=3):
        P.append([H, H * s[0], H * s[1], H * s[2]])
    base = [Decimal(0), H, phi / 2, 1 / (2 * phi)]

    def parity(p):
        return sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4)) % 2

    for p in itertools.permutations(range(4)):
        if parity(p):
            continue
        for s in itertools.product((1, -1), repeat=2):
            q = [None] * 4
            sg = [1, 1, s[0], s[1]]
            for i in range(4):
                q[p[i]] = base[i] * sg[i]
            P.append(q)
    return dict(t=11, N=120, points_mod_sign=[[str(c) for c in p] for p in P])


def _inject_raw_field(raw_text, key, raw_value):
    needle = '"%s":' % key
    idx = raw_text.find(needle)
    _require(idx >= 0, "could not locate key %r in raw certificate text" % (key,))
    val_start = idx + len(needle)
    while val_start < len(raw_text) and raw_text[val_start] in " \t\r\n":
        val_start += 1
    val_end = val_start
    while val_end < len(raw_text) and raw_text[val_end] not in ",}":
        val_end += 1
    return raw_text[:val_start] + raw_value + raw_text[val_end:]


def run_hardening_controls(root):
    """Run -O-safe parser, schema, bound, metadata-linkage, and witness rejection checks."""
    failures = []
    tmp_files = []

    def expect_value_error(label, fn, expected_substr=None):
        try:
            fn()
        except ValueError as exc:
            msg = str(exc)
            if expected_substr is not None and expected_substr not in msg:
                print(
                    "[NEG HARDEN] %-46s FAIL (wrong reason: %r; expected %r)"
                    % (label, msg, expected_substr)
                )
                failures.append("%s raised unexpected ValueError: %s" % (label, msg))
                return
            print("[NEG HARDEN] %-46s REJECTED (ValueError)" % label)
            return
        print("[NEG HARDEN] %-46s FAIL (not rejected)" % label)
        failures.append("%s was not rejected" % label)

    try:
        # A. Hostile raw JSON payloads against verify_moments.run
        raw_payloads = [
            ("verify_moments NaN", '{"t": 11, "N": 4, "contraction": NaN, "points_mod_sign": [["1","0","0","0"],["0","1","0","0"]]}', "Disallowed JSON constant"),
            ("verify_moments Infinity", '{"t": 11, "N": 4, "contraction": Infinity, "points_mod_sign": [["1","0","0","0"],["0","1","0","0"]]}', "Disallowed JSON constant"),
            ("verify_moments -Infinity", '{"t": 11, "N": 4, "contraction": -Infinity, "points_mod_sign": [["1","0","0","0"],["0","1","0","0"]]}', "Disallowed JSON constant"),
            ("verify_moments 1e999", '{"t": 11, "N": 4, "contraction": 1e999, "points_mod_sign": [["1","0","0","0"],["0","1","0","0"]]}', "Non-finite JSON float"),
            ("verify_moments duplicate key", '{"t": 11, "t": 13, "N": 4, "points_mod_sign": [["1","0","0","0"],["0","1","0","0"]]}', "Duplicate JSON key"),
            ("verify_moments bool t", '{"t": true, "N": 4, "points_mod_sign": [["1","0","0","0"],["0","1","0","0"]]}', "t must be an int"),
            ("verify_moments bool N", '{"t": 1, "N": false, "points_mod_sign": [["1","0","0","0"],["0","1","0","0"]]}', "N must be an int"),
            ("verify_moments bool coord", '{"t": 1, "N": 4, "points_mod_sign": [[true,"0","0","0"],["0","1","0","0"]]}', "must not be a bool"),
            ("verify_moments NaN string coord", '{"t": 1, "N": 4, "points_mod_sign": [["NaN","0","0","0"],["0","1","0","0"]]}', "not a valid finite decimal string"),
            ("verify_moments Infinity string coord", '{"t": 1, "N": 4, "points_mod_sign": [["Infinity","0","0","0"],["0","1","0","0"]]}', "not a valid finite decimal string"),
            ("verify_moments 1e999 string coord", '{"t": 1, "N": 4, "points_mod_sign": [["1e999","0","0","0"],["0","1","0","0"]]}', "must be finite"),
            ("verify_moments count mismatch (-O check)", '{"t": 1, "N": 6, "points_mod_sign": [["1","0","0","0"],["0","1","0","0"]]}', "count mismatch"),
            ("verify_moments stripped metadata rejected", '{"t": 1, "N": 4, "points_mod_sign": [["1","0","0","0"],["0","1","0","0"]]}', "missing required metadata"),
        ]
        for label, payload, substr in raw_payloads:
            p = write_tmp_text(payload)
            tmp_files.append(p)
            expect_value_error(label, lambda path=p: V.run(path), substr)

        # B. Pre-validate baseline certificates before running mutations
        cert13_path = os.path.join(root, "certificates", "s3_t13_N288.json")
        cert13 = _load_strict_json(cert13_path)
        P13, _, _ = V.validate_certificate(cert13)
        V.validate_point_norms(P13)
        ok13, msg13 = V.run(cert13_path)
        _require(ok13, "baseline certificate s3_t13_N288.json failed verification: %s" % msg13)
        with open(cert13_path, "r", encoding="utf-8") as fi:
            cert13_raw = fi.read()

        cert21_path = os.path.join(root, "certificates", "s3_t21_N1152.json")
        cert21 = _load_strict_json(cert21_path)
        P21, _, _ = V.validate_certificate(cert21)
        V.validate_point_norms(P21)

        cert47_path = os.path.join(root, "certificates", "s3_t47_N11328.json")
        cert47 = _load_strict_json(cert47_path)
        P47, _, _ = V.validate_certificate(cert47)
        V.validate_point_norms(P47)

        # B1. Corrupted exported bounds, counts, and linkage on s3_t13_N288.json
        cert_mutations = [
            ("cert contraction >= 1", {"contraction": 1.0}, "contraction out of upper bound"),
            ("cert contraction < 0", {"contraction": -0.01}, "contraction must not be negative"),
            ("cert contraction inconsistent 0.5", {"contraction": 0.5}, "krawczyk_relative_radius"),
            ("cert krawczyk_relative_radius >= 1", {"krawczyk_relative_radius": 1.0}, "krawczyk_relative_radius out of upper bound"),
            ("cert krawczyk_relative_radius == 0", {"krawczyk_relative_radius": 0}, "krawczyk_relative_radius"),
            ("cert krawczyk_pass False", {"krawczyk_pass": False}, "krawczyk_pass must be True"),
            ("cert krawczyk_pass non-bool int", {"krawczyk_pass": 1}, "krawczyk_pass must be a bool"),
            ("cert distinct_pass False", {"distinct_pass": False}, "distinct_pass must be True"),
            ("cert max_abs_inner_product >= 1", {"max_abs_inner_product": 1.0}, "max_abs_inner_product out of upper bound"),
            ("cert max_abs_inner_product == 0", {"max_abs_inner_product": 0}, "min_chord_distance inconsistent"),
            ("cert min_chord_distance <= 0", {"min_chord_distance": 0.0}, "min_chord_distance out of lower bound"),
            ("cert min_chord_distance == 2", {"min_chord_distance": 2}, "min_chord_distance inconsistent"),
            ("cert preconditioned_residual NaN str", {"preconditioned_residual": "nan"}, "not a valid finite non-negative residual"),
            ("cert preconditioned_residual == '1'", {"preconditioned_residual": "1"}, "Krawczyk inclusion violated"),
            ("cert preconditioned_residual '[1 +/- 1e-80]'", {"preconditioned_residual": "[1 +/- 1e-80]"}, "Krawczyk inclusion violated"),
            ("cert preconditioned_residual '[0 +/- 2]'", {"preconditioned_residual": "[0 +/- 2]"}, "Krawczyk inclusion violated"),
            ("cert preconditioned_residual '-1e-999'", {"preconditioned_residual": "-1e-999"}, "no negative sign"),
            ("cert preconditioned_residual '[-1e-999 +/- 0]'", {"preconditioned_residual": "[-1e-999 +/- 0]"}, "no negative sign"),
            ("cert box_radius '2^-400'", {"box_radius": "2^-400"}, "Krawczyk inclusion violated"),
            ("cert orbit_sizes sum mismatch", {"orbit_sizes": [48, 48, 47]}, "orbit_sizes[2] does not divide"),
            ("cert M_so3 mismatch", {"M_so3": 143}, "M_so3 inconsistent"),
            ("cert N count mismatch", {"N": 286}, "count mismatch"),
            ("cert order=96 mismatch", {"order": 96}, "group order mismatch"),
            ("cert order=96 + orbit_sizes=[96,24,24]", {"order": 96, "orbit_sizes": [96, 24, 24]}, "group order mismatch"),
            ("cert orbit_decomposition='6 x 24'", {"orbit_decomposition": "6 x 24"}, "orbit_decomposition mismatch"),
            ("cert coordinated eq/fixed shift", {"equations": 5, "design_equations": 5, "square_system_size": 8, "fixed": 0, "fixed_coords": []}, "reduced design_equations mismatch"),
        ]
        for label, patch, substr in cert_mutations:
            mutated = copy.deepcopy(cert13)
            mutated.update(patch)
            p = write_tmp_json(mutated)
            tmp_files.append(p)
            expect_value_error(label, lambda path=p: V.run(path), substr)

        # B2. Raw JSON underflow (-1e-999, 1e-999) and signed negative zero (-0.0) mutations
        for field in ("contraction", "krawczyk_relative_radius", "max_abs_inner_product"):
            raw_mut = _inject_raw_field(cert13_raw, field, "-0.0")
            p = write_tmp_text(raw_mut)
            tmp_files.append(p)
            expect_value_error("cert raw %s=-0.0" % field, lambda path=p: V.run(path), "must not be negative")

            raw_mut_neg_uf = _inject_raw_field(cert13_raw, field, "-1e-999")
            p_neg = write_tmp_text(raw_mut_neg_uf)
            tmp_files.append(p_neg)
            expect_value_error("cert raw %s=-1e-999" % field, lambda path=p_neg: V.run(path), "Underflowing JSON float")

        # Positive underflow raw contraction=1e-999 with d="0", r=0
        raw_pos_uf = _inject_raw_field(cert13_raw, "preconditioned_residual", '"0"')
        raw_pos_uf = _inject_raw_field(raw_pos_uf, "contraction", "1e-999")
        raw_pos_uf = _inject_raw_field(raw_pos_uf, "krawczyk_relative_radius", "0")
        p_pos_uf = write_tmp_text(raw_pos_uf)
        tmp_files.append(p_pos_uf)
        expect_value_error("cert raw q=1e-999 positive underflow", lambda path=p_pos_uf: V.run(path), "Underflowing JSON float")

        # Subnormal ULP mismatch d="1e-381", q=r=5e-324
        raw_subnorm = _inject_raw_field(cert13_raw, "preconditioned_residual", '"1e-381"')
        raw_subnorm = _inject_raw_field(raw_subnorm, "contraction", "5e-324")
        raw_subnorm = _inject_raw_field(raw_subnorm, "krawczyk_relative_radius", "5e-324")
        p_subnorm = write_tmp_text(raw_subnorm)
        tmp_files.append(p_subnorm)
        expect_value_error("cert subnormal d=1e-381 q=r=5e-324", lambda path=p_subnorm: V.run(path), "krawczyk_relative_radius inconsistent")

        # B3. Corrupted centers, invariant_dims, stripped metadata, orbit closure on t=13, t=21, t=47
        mut_c13_center = copy.deepcopy(cert13)
        mut_c13_center["centers"][0] = "2"
        p = write_tmp_json(mut_c13_center)
        tmp_files.append(p)
        expect_value_error("cert t=13 centers[0]='2'", lambda path=p: V.run(path), "unit norm")

        # t=13 centers[0] += 1e-13 (box excludes all unit vectors)
        mut_c13_box = copy.deepcopy(cert13)
        with localcontext() as ctx:
            ctx.prec = 200
            mut_c13_box["centers"][0] = str(Decimal(mut_c13_box["centers"][0]) + Decimal("1e-13"))
        p_c13_box = write_tmp_json(mut_c13_box)
        tmp_files.append(p_c13_box)
        expect_value_error("cert t=13 centers[0]+=1e-13 box norm", lambda path=p_c13_box: V.run(path), "unit norm")

        mut_c13_drop_centers = copy.deepcopy(cert13)
        del mut_c13_drop_centers["centers"]
        p = write_tmp_json(mut_c13_drop_centers)
        tmp_files.append(p)
        expect_value_error("cert t=13 drop centers", lambda path=p: V.run(path), "missing centers")

        mut_c13_inv = copy.deepcopy(cert13)
        mut_c13_inv["invariant_dims"][1] = 999
        p = write_tmp_json(mut_c13_inv)
        tmp_files.append(p)
        expect_value_error("cert t=13 invariant_dims[1]=999", lambda path=p: V.run(path), "invariant_dims mismatch")

        mut_c13_invo = copy.deepcopy(cert13)
        mut_c13_invo["invariant_dims_O"][1] = 999
        p = write_tmp_json(mut_c13_invo)
        tmp_files.append(p)
        expect_value_error("cert t=13 invariant_dims_O[1]=999", lambda path=p: V.run(path), "invariant_dims_O mismatch")

        mut_c13_stripped = {"t": cert13["t"], "N": cert13["N"], "points_mod_sign": cert13["points_mod_sign"]}
        p = write_tmp_json(mut_c13_stripped)
        tmp_files.append(p)
        expect_value_error("cert t=13 stripped metadata", lambda path=p: V.run(path), "missing required metadata")

        mut_c13_sep_both = copy.deepcopy(cert13)
        mut_c13_sep_both["max_abs_inner_product"] = 0.0
        mut_c13_sep_both["min_chord_distance"] = round(math.sqrt(2.0), 10)
        p = write_tmp_json(mut_c13_sep_both)
        tmp_files.append(p)
        expect_value_error("cert t=13 consistent bogus separation", lambda path=p: V.run(path), "max_abs_inner_product mismatch")

        mut_c21_center = copy.deepcopy(cert21)
        mut_c21_center["centers_u"][0][0] = "2"
        p = write_tmp_json(mut_c21_center)
        tmp_files.append(p)
        expect_value_error("cert t=21 centers_u[0][0]='2'", lambda path=p: V.run(path), "unit norm")

        # t=21 centers_u[0][0] += 1e-13 (box excludes all unit vectors)
        mut_c21_box = copy.deepcopy(cert21)
        with localcontext() as ctx:
            ctx.prec = 200
            mut_c21_box["centers_u"][0][0] = str(Decimal(mut_c21_box["centers_u"][0][0]) + Decimal("1e-13"))
        p_c21_box = write_tmp_json(mut_c21_box)
        tmp_files.append(p_c21_box)
        expect_value_error("cert t=21 centers_u[0][0]+=1e-13 box norm", lambda path=p_c21_box: V.run(path), "unit norm")

        # t=21 swap group L/R and chiL/chiR (wrong-side group action)
        mut_c21_swap_lr = copy.deepcopy(cert21)
        mut_c21_swap_lr["group"]["L"], mut_c21_swap_lr["group"]["R"] = mut_c21_swap_lr["group"]["R"], mut_c21_swap_lr["group"]["L"]
        mut_c21_swap_lr["group"]["chiL"], mut_c21_swap_lr["group"]["chiR"] = mut_c21_swap_lr["group"]["chiR"], mut_c21_swap_lr["group"]["chiL"]
        p_c21_swap_lr = write_tmp_json(mut_c21_swap_lr)
        tmp_files.append(p_c21_swap_lr)
        expect_value_error("cert t=21 swapped L/R group action", lambda path=p_c21_swap_lr: V.run(path), "group-action image not found")

        # t=21 single non-representative point norm violation
        mut_c21_ptnorm = copy.deepcopy(cert21)
        mut_c21_ptnorm["points_mod_sign"][7][0] = "2"
        p_c21_ptnorm = write_tmp_json(mut_c21_ptnorm)
        tmp_files.append(p_c21_ptnorm)
        expect_value_error("cert t=21 points_mod_sign[7][0]='2'", lambda path=p_c21_ptnorm: V.run(path), "violates unit norm")

        mut_c21_inv = copy.deepcopy(cert21)
        mut_c21_inv["invariant_dims"][1] = 999
        p = write_tmp_json(mut_c21_inv)
        tmp_files.append(p)
        expect_value_error("cert t=21 invariant_dims[1]=999", lambda path=p: V.run(path), "invariant_dims mismatch")

        mut_c21_trunc = copy.deepcopy(cert21)
        mut_c21_trunc["centers_u"][0] = mut_c21_trunc["centers_u"][0][:2]
        mut_c21_trunc["unknowns"] = 46
        mut_c21_trunc["design_equations"] = 33
        mut_c21_trunc["equations"] = 33
        mut_c21_trunc["square_system_size"] = 45
        p = write_tmp_json(mut_c21_trunc)
        tmp_files.append(p)
        expect_value_error("cert t=21 coordinated truncated center", lambda path=p: V.run(path), "design_equations mismatch")

        mut_c47_swap = copy.deepcopy(cert47)
        mut_c47_swap["orbit_sizes"][0], mut_c47_swap["orbit_sizes"][29] = (
            mut_c47_swap["orbit_sizes"][29],
            mut_c47_swap["orbit_sizes"][0],
        )
        p = write_tmp_json(mut_c47_swap)
        tmp_files.append(p)
        expect_value_error("cert t=47 swapped orbit_sizes[0]<->[29]", lambda path=p: V.run(path), "centers_u[0] length")

        # C02: t=13 centers[0] += 1e-13 paired with widened box_radius 2^-40 and recomputed relative radius
        mut_c13_widen = copy.deepcopy(cert13)
        with localcontext() as ctx:
            ctx.prec = 250
            m_res = re.match(r"\[(\S+) \+/- (\S+)\]", mut_c13_widen["preconditioned_residual"])
            _require(m_res is not None, "unexpected residual format in t=13 seed")
            mid_s = m_res.group(1)
            mut_c13_widen["centers"][0] = str(Decimal(mut_c13_widen["centers"][0]) + Decimal("1e-13"))
            mut_c13_widen["box_radius"] = "2^-40"
            mut_c13_widen["krawczyk_relative_radius"] = float(Decimal(mid_s) * (Decimal(2) ** 40) + Decimal(repr(mut_c13_widen["contraction"])))
        p = write_tmp_json(mut_c13_widen)
        tmp_files.append(p)
        expect_value_error("cert t=13 widened box_radius 2^-40 with A01 shift", lambda path=p: V.run(path), "box_radius must be '2^-200'")

        # C03: t=21 centers_u[0][0] += 1e-13 paired with widened box_radius 2^-40 and recomputed relative radius
        mut_c21_widen = copy.deepcopy(cert21)
        with localcontext() as ctx:
            ctx.prec = 250
            m_res = re.match(r"\[(\S+) \+/- (\S+)\]", mut_c21_widen["preconditioned_residual"])
            _require(m_res is not None, "unexpected residual format in t=21 seed")
            mid_s = m_res.group(1)
            mut_c21_widen["centers_u"][0][0] = str(Decimal(mut_c21_widen["centers_u"][0][0]) + Decimal("1e-13"))
            mut_c21_widen["box_radius"] = "2^-40"
            mut_c21_widen["krawczyk_relative_radius"] = float(Decimal(mid_s) * (Decimal(2) ** 40) + Decimal(repr(mut_c21_widen["contraction"])))
        p = write_tmp_json(mut_c21_widen)
        tmp_files.append(p)
        expect_value_error("cert t=21 widened box_radius 2^-40 with A02 shift", lambda path=p: V.run(path), "box_radius must be '2^-200'")

        # B14: t=13 norm-preserving 1e-51 rotation of centers[0:2] (outside 2^-200 box)
        mut_c13_rot51 = copy.deepcopy(cert13)
        with localcontext() as ctx:
            ctx.prec = 250
            c0 = Decimal(mut_c13_rot51["centers"][0])
            c1 = Decimal(mut_c13_rot51["centers"][1])
            theta = Decimal("1e-51")
            ct = Decimal(1) - (theta * theta) / Decimal(2)
            st = theta - (theta * theta * theta) / Decimal(6)
            mut_c13_rot51["centers"][0] = str(c0 * ct - c1 * st)
            mut_c13_rot51["centers"][1] = str(c0 * st + c1 * ct)
        p = write_tmp_json(mut_c13_rot51)
        tmp_files.append(p)
        expect_value_error("cert t=13 norm-preserving 1e-51 center rotation", lambda path=p: V.run(path), "exceeds tolerance")

        # precision_bits tampering
        mut_c13_prec = copy.deepcopy(cert13)
        mut_c13_prec["precision_bits"] = 64
        p = write_tmp_json(mut_c13_prec)
        tmp_files.append(p)
        expect_value_error("cert t=13 precision_bits=64", lambda path=p: V.run(path), "precision_bits must be 384")

        # C. Hostile witness & parameter controls on Krawczyk certifiers (when python-flint is installed)
        try:
            from flint import arb
            import certify_krawczyk
            import certify_t13

            w21_path = os.path.join(root, "data", "witnesses", "s3_t21_N1152.json")
            w21 = _load_strict_json(w21_path)
            certify_krawczyk.validate_witness(w21)

            raw_witness_payloads = [
                ("witness NaN", '{"t": 21, "N": 1152, "n": 10, "order": 48, "group": {"L": "D4", "R": "C12", "m": 2, "chiL": [0, 1], "chiR": [1, 0]}, "reps": [[NaN, 0, 0, 1]]}', "Disallowed JSON constant"),
                ("witness Infinity", '{"t": 21, "N": 1152, "n": 10, "order": 48, "group": {"L": "D4", "R": "C12", "m": 2, "chiL": [0, 1], "chiR": [1, 0]}, "reps": [[Infinity, 0, 0, 1]]}', "Disallowed JSON constant"),
                ("witness -Infinity", '{"t": 21, "N": 1152, "n": 10, "order": 48, "group": {"L": "D4", "R": "C12", "m": 2, "chiL": [0, 1], "chiR": [1, 0]}, "reps": [[-Infinity, 0, 0, 1]]}', "Disallowed JSON constant"),
                ("witness 1e999", '{"t": 21, "N": 1152, "n": 10, "order": 48, "group": {"L": "D4", "R": "C12", "m": 2, "chiL": [0, 1], "chiR": [1, 0]}, "reps": [[1e999, 0, 0, 1]]}', "Non-finite JSON float"),
                ("witness duplicate key", '{"t": 21, "t": 23, "N": 1152, "n": 10, "order": 48, "group": {"L": "D4", "R": "C12", "m": 2, "chiL": [0, 1], "chiR": [1, 0]}, "reps": [[1, 0, 0, 0]]}', "Duplicate JSON key"),
            ]
            for label, payload, substr in raw_witness_payloads:
                p = write_tmp_text(payload)
                tmp_files.append(p)
                expect_value_error(label, lambda path=p: certify_krawczyk.main(path, None), substr)

            witness_mutations = [
                ("witness bool n", {"n": True}, "n must be an int"),
                ("witness bool order", {"order": True}, "order must be an int"),
                ("witness order mismatch", {"order": 47}, "group order mismatch"),
                ("witness N mismatch", {"N": 1150}, "inconsistent with orbit decomposition"),
                ("witness t != 2n+1", {"t": 23}, "witness t must equal 2*n + 1"),
                ("witness invalid group char", {"group": {"L": "D4", "R": "C12", "m": 3, "chiL": [1, 1], "chiR": [1, 0]}}, "character condition"),
            ]
            for label, patch, substr in witness_mutations:
                mutated = copy.deepcopy(w21)
                mutated.update(patch)
                p = write_tmp_json(mutated)
                tmp_files.append(p)
                expect_value_error(label, lambda path=p: certify_krawczyk.main(path, None), substr)

            mut_bool_rep = copy.deepcopy(w21)
            mut_bool_rep["reps"][0][0] = True
            p_bool_rep = write_tmp_json(mut_bool_rep)
            tmp_files.append(p_bool_rep)
            expect_value_error("witness bool rep coord", lambda path=p_bool_rep: certify_krawczyk.main(path, None), "must not be a bool")

            expect_value_error("certify_krawczyk NaN corrupt", lambda: certify_krawczyk.main(w21_path, None, corrupt=float("nan")), "must be finite")
            expect_value_error("certify_krawczyk Inf corrupt", lambda: certify_krawczyk.main(w21_path, None, corrupt=float("inf")), "must be finite")
            expect_value_error("certify_krawczyk bool corrupt", lambda: certify_krawczyk.main(w21_path, None, corrupt=True), "must be a finite number")

            expect_value_error("certify_t13 NaN corrupt", lambda: certify_t13.main(out=None, corrupt=float("nan")), "must be finite")
            expect_value_error("certify_t13 Inf corrupt", lambda: certify_t13.main(out=None, corrupt=float("inf")), "must be finite")
            expect_value_error("certify_t13 bool corrupt", lambda: certify_t13.main(out=None, corrupt=True), "must be a finite number")
            expect_value_error("certify_t13 integer(NaN)", lambda: certify_t13.integer(arb("nan")), "must be a finite Arb ball")
            expect_value_error("certify_t13 integer(wide ball)", lambda: certify_t13.integer(arb(1, 0.1)), "unique integer")
        except ImportError:
            print("[SKIP] python-flint not installed; skipped Krawczyk hardening negative controls")
    finally:
        for p in tmp_files:
            if os.path.exists(p):
                os.unlink(p)

    return failures


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if len(sys.argv) == 2 and sys.argv[1] == "--selftest":
        failures = run_hardening_controls(root)
        if failures:
            print("HARDENING SELFTEST FAILED:", failures)
            return 1
        print("ALL HARDENING SELFTEST CONTROLS PASSED (0 failures).")
        return 0
    _require(len(sys.argv) == 1, "Usage: negative_controls.py [--selftest]")

    cert_paths = sorted(
        glob.glob(os.path.join(root, "certificates", "s3_t*_N*.json")),
        key=_cert_sort_key,
    )
    _require(len(cert_paths) == 12, "Expected 12 certificate files, found %d" % len(cert_paths))

    failures = []
    tmp_files = []

    try:
        # 1. 600-cell positive and negative controls (synthetic point-only fixture)
        c600_path = write_tmp_json(build_600_cell())
        tmp_files.append(c600_path)

        ok, msg = V.run(c600_path, allow_minimal_fixture=True)
        print("[POS] 600-cell t=11:", "PASS" if ok else "FAIL", "-", msg)
        if not ok:
            failures.append("600-cell t=11 positive control failed")

        ok, msg = V.run(c600_path, corrupt=17, corrupt_mode="rotate", allow_minimal_fixture=True)
        print("[NEG] 600-cell 1e-12 rot:", "REJECTED" if not ok else "FAIL", "-", msg)
        if ok:
            failures.append("600-cell 1e-12 rotation was not rejected")

        ok, msg = V.run(c600_path, override_t=13, allow_minimal_fixture=True)
        print("[NEG] 600-cell false t=13:", "REJECTED" if not ok else "FAIL", "-", msg)
        if ok:
            failures.append("600-cell false t=13 was not rejected")

        # 2. All 12 designs: positive + 4 hostile negative controls each (48 negative trials)
        for path in cert_paths:
            name = os.path.basename(path)
            meta = _load_strict_json(path)
            t = _require_int(meta.get("t"), "t", min_value=1)

            ok, msg = V.run(path)
            print("[POS] %-20s (t=%2d):" % (name, t), "PASS" if ok else "FAIL", "-", msg)
            if not ok:
                failures.append("%s unaltered failed" % name)

            for mode in ("rotate", "scale", "duplicate"):
                ok_neg, msg_neg = V.run(path, corrupt=7, corrupt_mode=mode)
                print("  [NEG %-9s] %s - %s" % (mode, "REJECTED" if not ok_neg else "FAIL", msg_neg))
                if ok_neg:
                    failures.append("%s %s control not rejected" % (name, mode))

            ok_bump, msg_bump = V.run(path, override_t=t + 2)
            print(
                "  [NEG t->%-2d    ] %s - %s"
                % (t + 2, "REJECTED" if not ok_bump else "FAIL", msg_bump)
            )
            if ok_bump:
                failures.append("%s false t=%d not rejected" % (name, t + 2))

        # 3. Krawczyk certifier negative controls (if python-flint is available)
        try:
            import certify_krawczyk
            import certify_t13

            rc13 = certify_t13.main(out=None, corrupt=1e-12)
            print("[NEG] certify_t13 1e-12 perturbation:", "REJECTED" if rc13 != 0 else "FAIL")
            if rc13 == 0:
                failures.append("certify_t13 1e-12 perturbation was not rejected")

            w21 = os.path.join(root, "data", "witnesses", "s3_t21_N1152.json")
            rc21 = certify_krawczyk.main(w21, None, corrupt=1e-12)
            print("[NEG] certify_krawczyk t=21 1e-12 perturbation:", "REJECTED" if rc21 != 0 else "FAIL")
            if rc21 == 0:
                failures.append("certify_krawczyk t=21 1e-12 perturbation was not rejected")
        except ImportError:
            print("[SKIP] python-flint not installed; skipped Krawczyk certifier negative controls")

        # 4. -O-safe parser, schema, bound, metadata-linkage, and witness hardening negative controls
        failures.extend(run_hardening_controls(root))
    finally:
        for p in tmp_files:
            if os.path.exists(p):
                os.unlink(p)

    if failures:
        print("NEGATIVE CONTROLS FAILED:", failures)
        return 1
    print("ALL POSITIVE AND HOSTILE NEGATIVE CONTROLS PASSED (0 failures).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
