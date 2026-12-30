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
"""
import glob
import itertools
import json
import os
import sys
import tempfile
from decimal import Decimal, getcontext

import verify_moments as V

getcontext().prec = 70


def write_tmp_json(obj):
    f = tempfile.NamedTemporaryFile("w", suffix=".json", delete=False)
    json.dump(obj, f)
    f.close()
    return f.name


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


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    cert_paths = sorted(
        glob.glob(os.path.join(root, "certificates", "s3_t*_N*.json")),
        key=lambda p: int(os.path.basename(p).split("_")[1][1:]),
    )
    assert len(cert_paths) == 12, "Expected 12 certificate files, found %d" % len(cert_paths)

    failures = []
    tmp_files = []

    try:
        # 1. 600-cell positive and negative controls
        c600_path = write_tmp_json(build_600_cell())
        tmp_files.append(c600_path)

        ok, msg = V.run(c600_path)
        print("[POS] 600-cell t=11:", "PASS" if ok else "FAIL", "-", msg)
        if not ok:
            failures.append("600-cell t=11 positive control failed")

        ok, msg = V.run(c600_path, corrupt=17, corrupt_mode="rotate")
        print("[NEG] 600-cell 1e-12 rot:", "REJECTED" if not ok else "FAIL", "-", msg)
        if ok:
            failures.append("600-cell 1e-12 rotation was not rejected")

        ok, msg = V.run(c600_path, override_t=13)
        print("[NEG] 600-cell false t=13:", "REJECTED" if not ok else "FAIL", "-", msg)
        if ok:
            failures.append("600-cell false t=13 was not rejected")

        # 2. All 12 designs: positive + 4 hostile negative controls each (48 negative trials)
        for path in cert_paths:
            name = os.path.basename(path)
            with open(path) as fi:
                meta = json.load(fi)
            t = meta["t"]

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
