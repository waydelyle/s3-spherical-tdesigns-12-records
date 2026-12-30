#!/usr/bin/env python3
"""End-to-end verification runner for all 12 S^3 spherical t-designs.

Default mode runs the zero-dependency secondary moment verifier across all 12 certificates
plus the full positive and hostile negative control suite. Pass --krawczyk to also re-run the
384-bit Arb Krawczyk existence proofs (requires python-flint) on all 12 designs.
"""
import argparse
import glob
import os
import re
import subprocess
import sys

_WITNESS_RE = re.compile(r"^s3_t(\d+)_N(\d+)\.json$")


def _require(cond, msg):
    if not cond:
        raise ValueError(msg)


def _python_cmd(*args):
    """Build a child Python command preserving -B and -O/-OO flags."""
    cmd = [sys.executable]
    if sys.dont_write_bytecode:
        cmd.append("-B")
    if sys.flags.optimize:
        cmd.append("-" + "O" * sys.flags.optimize)
    cmd.extend(args)
    return cmd


def _witness_sort_key(path):
    name = os.path.basename(path)
    match = _WITNESS_RE.fullmatch(name)
    _require(match is not None, "Unexpected witness filename: %r" % (name,))
    return int(match.group(1)), int(match.group(2))


def main():
    parser = argparse.ArgumentParser(description="Verify all 12 S^3 spherical t-design certificates.")
    parser.add_argument(
        "--krawczyk",
        action="store_true",
        help="Also re-run 384-bit Arb Krawczyk certification on all 12 designs (requires python-flint).",
    )
    args = parser.parse_args()

    vdir = os.path.dirname(os.path.abspath(__file__))
    root = os.path.dirname(vdir)

    if args.krawczyk:
        print("=== Running 384-bit Krawczyk certification on t = 13 ===")
        rc = subprocess.call(_python_cmd(os.path.join(vdir, "certify_t13.py"), "-"))
        if rc != 0:
            return rc
        witnesses = sorted(
            glob.glob(os.path.join(root, "data", "witnesses", "s3_t*_N*.json")),
            key=_witness_sort_key,
        )
        _require(len(witnesses) == 11, "Expected 11 witness files, found %d" % len(witnesses))
        for w in witnesses:
            print("=== Running 384-bit Krawczyk certification on %s ===" % os.path.basename(w))
            rc = subprocess.call(_python_cmd(os.path.join(vdir, "certify_krawczyk.py"), w, "-"))
            if rc != 0:
                return rc

    print("=== Running standalone moment checks and hostile negative controls ===")
    return subprocess.call(_python_cmd(os.path.join(vdir, "negative_controls.py")))


if __name__ == "__main__":
    sys.exit(main())
