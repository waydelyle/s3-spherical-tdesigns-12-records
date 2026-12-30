#!/usr/bin/env python3
"""Rigorous 384-bit Krawczyk existence certificate for the t = 13, N = 288 (SO(3) L = 6, M = 144) design.

Separate fresh construction (does not read a floating-point seed file):
Group Gamma = (D4 x C12) / Z2 (order 48 modulo sign), 3 free orbits (3 x 48 = 144 modulo sign, N = 288).
In unreduced 3-orbit coordinates the Jacobian is singular. We therefore impose a sufficient reduced
twisted-fiber octahedral ansatz:
    x1 = y,
    x2 = g * y * (c1 + s1 k),
    x3 = g^2 * y * (c2 + s2 k),
with g = (1 + i + j + k) / 2 in 2O and unit-circle phases (c1, s1), (c2, s2).

Exact finite-group closure of O (replacing any numerical near-coincidence check):
Under conjugation q -> l q conj(l) on pure imaginary quaternions span{i, j, k}, the lifted group D4
maps onto the exact order-8 subgroup of SO(3) preserving the unoriented k axis (determinant +1 signed
permutation matrices with |M_{3,3}| = 1). The element g = (1 + i + j + k) / 2 satisfies g^3 = -1 and
conjugates (i, j, k) -> (j, k, i), a 3-cycle of the coordinate axes. Thus the three cosets D4, g D4,
g^2 D4 are pairwise disjoint (distinguished by the image of the unoriented k axis) and have total size
3 * 8 = 24 = |O|, exhausting the entire determinant-+1 signed permutation group O subset SO(3).
Hence the Hopf projection x -> x k conj(x) maps the three D4-orbits onto one exact O-orbit of 24 points
on S^2 (McLaren's improved snub cube, a spherical 7-design on S^2) with uniform SO(3) fiber size 6.

Gamma-invariant harmonics of degree 2k (k <= 6) split by right weight m in {0, +-6}:
  - m = 0: functions of the Hopf projection; summed over the three cosets they become O-invariant, so
    only degrees k = 4 and k = 6 (1 invariant each; O has none at k = 1, 2, 3, 5) remain: 2 design equations.
  - m = +-6: only k = 6 survives, contributing 2 real equations.
Together with 3 unit-norm constraints (|y|^2 = 1, c1^2 + s1^2 = 1, c2^2 + s2^2 = 1), this yields a
regular 7-equation system in 8 real unknowns z = (y0, y1, y2, y3, c1, s1, c2, s2). Fixing one
coordinate (exact 0-based index recorded in fixed_coords) yields a nonsingular 7x7 Krawczyk proof.
"""
import json
import random
import sys
import time
from flint import arb, arb_mat, ctx, fmpq
import certify_krawczyk as C

PREC_BITS = 384
CENTER_DIGITS = 75
POINT_DIGITS = 60
ctx.prec = PREC_BITS

n = 6
spec = dict(L="D4", R="C12", m=2, chiL=[0, 1], chiR=[1, 0])
H = arb(1) / 2
g1 = (H, H, H, H)
g2 = C.qmul(g1, g1)
D4 = C.factor("D4")
O = [C.qmul(h, l) for h in ((arb(1), arb(0), arb(0), arb(0)), g1, g2) for l, _, _ in D4]


def _mat3_mul(A, B):
    return tuple(
        tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3))
        for i in range(3)
    )


def _mat3_det(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def verify_octahedral_coset_closure():
    """Exact algebraic verification that O = D4 union g*D4 union g^2*D4 is the order-24 group of
    determinant-+1 signed 3x3 permutation matrices acting on span{i, j, k}, and that every Arb
    quaternion in O maps onto its corresponding exact integer rotation matrix.
    """
    # Exact integer generators on (i, j, k):
    # rot_k(pi/2): i -> j, j -> -i, k -> k
    R_k = ((0, -1, 0), (1, 0, 0), (0, 0, 1))
    # flip_i (conj by i): i -> i, j -> -j, k -> -k
    F_i = ((1, 0, 0), (0, -1, 0), (0, 0, -1))
    # cyclic axis permutation g = (1+i+j+k)/2: i -> j, j -> k, k -> i
    G_cyc = ((0, 0, 1), (1, 0, 0), (0, 1, 0))
    I3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))

    # Build D4 exact matrices in the same order as C.factor('D4')
    d4_mats = []
    cur = I3
    for _ in range(4):
        d4_mats.append(cur)
        d4_mats.append(_mat3_mul(cur, F_i))
        cur = _mat3_mul(cur, R_k)
    assert len(set(d4_mats)) == 8
    assert all(_mat3_det(M) == 1 and abs(M[2][2]) == 1 for M in d4_mats)

    # Check g^3 = I3 and cosets g^a * D4 are pairwise disjoint of size 8
    G2 = _mat3_mul(G_cyc, G_cyc)
    assert _mat3_mul(G2, G_cyc) == I3
    o_mats = [_mat3_mul(P, M) for P in (I3, G_cyc, G2) for M in d4_mats]
    o_set = set(o_mats)
    assert len(o_mats) == 24 and len(o_set) == 24

    # Exact closure under integer matrix multiplication (finite group axiom)
    for A in o_set:
        assert _mat3_det(A) == 1
        for B in o_set:
            assert _mat3_mul(A, B) in o_set

    # Verify each Arb quaternion q in O induces the exact integer matrix via v -> q v conj(q)
    for q, M_int in zip(O, o_mats):
        qc = (q[0], -q[1], -q[2], -q[3])
        for col in range(3):
            e = [arb(0)] * 4
            e[col + 1] = arb(1)
            img = C.qmul(C.qmul(q, tuple(e)), qc)
            assert img[0].contains(0)
            for row in range(3):
                assert img[row + 1].contains(M_int[row][col])
    return True


def chi(q, k):
    y = 4 * q[0] * q[0] - 2
    a, b = arb(1), y + 1
    for _ in range(k - 1):
        a, b = b, y * b - a
    return b if k else arb(1)


def integer(v):
    z = v.unique_fmpz()
    assert z is not None and v.rad() < 1e-30
    return int(z)


def main(out=None, corrupt=0.0):
    t0 = time.time()
    assert verify_octahedral_coset_closure() and len(O) == 24

    els = C.build(spec)
    e = C.dims(els, n)
    assert e[1:] == [0, 1, 0, 2, 1, 4]
    eO = [integer(sum((chi(q, k) for q in O), arb(0)) / 24) for k in range(n + 1)]
    assert eO == [1, 0, 0, 0, 1, 0, 1], eO
    eD = [integer(sum((chi(l, k) for l, _, _ in D4), arb(0)) / 8) for k in range(n + 1)]
    eS = [integer(sum(((-1) ** f * chi(l, k) for l, _, f in D4), arb(0)) / 8) for k in range(n + 1)]
    assert [eD[k] + (2 * eS[k] if k >= 6 else 0) for k in range(n + 1)] == e, (eD, eS)

    mats = [C.matrix(l, r) for l, r in els]
    # Right rotation by angle pi/6 multiplies weight m = +-6 by e^{+-i pi} = -1 and weight 0 by +1
    s = (arb.cos_pi_fmpq(fmpq(1, 12)), arb(0), arb(0), arb.sin_pi_fmpq(fmpq(1, 12)))
    one = (arb(1), arb(0), arb(0), arb(0))
    mats2 = [C.matrix(l, C.qmul(r, s)) for l, r in els]
    rng = random.Random(11)

    def rows(ms, p):
        return [
            [g[0][j] * p[0] + g[1][j] * p[1] + g[2][j] * p[2] + g[3][j] * p[3] for j in range(4)]
            for g in ms
        ]

    def pick():
        while True:
            p, q = C.ratpole(rng), C.ratpole(rng)
            A = [(rows(mats, z), rows(mats2, z)) for z in (p, q)]

            def h(i, x):
                a, ga = C.zonal(A[i][0], x, 6)
                b, gb = C.zonal(A[i][1], x, 6)
                return (a - b) / 2, [(u - v) / 2 for u, v in zip(ga, gb)]

            M = arb_mat([[h(i, z)[0] for z in (p, q)] for i in range(2)])
            if not M.det().contains(0):
                return h

    h6 = pick()

    # O-invariant weight-0 harmonics of degree 4 and 6: average over O and a 7-point right circle
    # modulo sign (7 rotations suffice to annihilate all nonzero right weights 0 < |m| <= 6).
    circ = [C.cis(j, 7) for j in range(7)]
    Ms = [C.matrix(l, r) for l in O for r in circ]

    def pick0(k):
        while True:
            p = C.ratpole(rng)
            rw = rows(Ms, p)
            if not C.zonal(rw, p, k)[0].contains(0):
                return lambda x: C.zonal(rw, x, k)

    f4, f6 = pick0(4), pick0(6)
    Lg = [C.matrix(q, one) for q in (one, g1, g2)]

    def system(z):
        y = z[:4]
        cs = [(arb(1), arb(0)), (z[4], z[5]), (z[6], z[7])]
        F = []
        J = []
        v, g = f4(y)
        F.append(v)
        J.append(g + [arb(0)] * 4)
        v, g = f6(y)
        F.append(v)
        J.append(g + [arb(0)] * 4)
        F2 = [arb(0)] * 2
        J2 = [[arb(0)] * 8 for _ in range(2)]
        for a in range(3):
            c, s_ = cs[a]
            w = [sum((Lg[a][i][j] * y[j] for j in range(4)), arb(0)) for i in range(4)]
            Rc = lambda u: [
                u[0] * c - u[3] * s_,
                u[1] * c + u[2] * s_,
                u[2] * c - u[1] * s_,
                u[3] * c + u[0] * s_,
            ]
            x = Rc(w)
            dc = w
            ds = [-w[3], w[2], -w[1], w[0]]
            cols = [Rc([Lg[a][i][j] for i in range(4)]) for j in range(4)]
            for i in range(2):
                v, g = h6(i, x)
                F2[i] += v
                for j in range(4):
                    J2[i][j] += sum((g[q] * cols[j][q] for q in range(4)), arb(0))
                if a:
                    J2[i][2 + 2 * a] += sum((g[q] * dc[q] for q in range(4)), arb(0))
                    J2[i][3 + 2 * a] += sum((g[q] * ds[q] for q in range(4)), arb(0))
        F += F2
        J += J2
        F.append(sum((c * c for c in y), arb(0)) - 1)
        J.append([2 * c for c in y] + [arb(0)] * 4)
        F.append(z[4] * z[4] + z[5] * z[5] - 1)
        J.append([arb(0)] * 4 + [2 * z[4], 2 * z[5], arb(0), arb(0)])
        F.append(z[6] * z[6] + z[7] * z[7] - 1)
        J.append([arb(0)] * 6 + [2 * z[6], 2 * z[7]])
        return arb_mat([[f] for f in F]), arb_mat(J)

    for _ in range(60):
        z = [arb(rng.gauss(0, 1)) for _ in range(8)]
        for a, b in ((0, 4), (4, 6), (6, 8)):
            r = sum((c * c for c in z[a:b]), arb(0)).sqrt()
            z[a:b] = [(c / r).mid() for c in z[a:b]]
        for _ in range(90):
            F, J = system(z)
            F, J = C.mid(F), C.mid(J)
            nr = max(abs(float(F[i, 0])) for i in range(7))
            if nr < 1e-90 or nr > 1e3:
                break
            S = J * J.transpose()
            for i in range(7):
                S[i, i] += arb(min(nr, 1.0)) * arb("1e-2")
            st = J.transpose() * S.solve(F)
            mx_st = max(abs(float(st[i, 0])) for i in range(8))
            sc = arb(min(1.0, 0.3 / mx_st)) if mx_st else arb(1)
            z = [(z[i] - sc * st[i, 0]).mid() for i in range(8)]
        if nr < 1e-90:
            if corrupt:
                z[0] += arb(corrupt)
            # Round to 75-digit decimal centers and certify directly at those exact serialized centers
            centers_str = [c.str(CENTER_DIGITS, radius=False) for c in z]
            z_dec = [arb(s_c) for s_c in centers_str]

            F, J = system(z_dec)
            fix = None
            for fx in range(8):
                piv = [i for i in range(8) if i != fx]
                Js = C.mid(arb_mat([[J[i, j] for j in piv] for i in range(7)]))
                d = abs(float(Js.det().mid()))
                if fix is None or d > fix[0]:
                    fix = (d, fx, piv, Js)
            _, fx, piv, Js = fix
            Y = C.mid(Js.inv())
            R = arb(2) ** (-200)
            box = [z_dec[i] if i == fx else z_dec[i] + arb(0, R) for i in range(8)]
            _, Jb = system(box)
            Q = Y * arb_mat([[Jb[i, j] for j in piv] for i in range(7)])
            contr = max(
                sum((abs((1 if i == j else 0) - Q[i, j]).upper() for j in range(7)), arb(0))
                for i in range(7)
            )
            yf = Y * F
            res = max(abs(yf[i, 0]).upper() for i in range(7))
            rel_rad = (res + contr * R) / R
            ok = bool(res + contr * R < R) and bool(contr < 1)

            y = box[:4]
            reps = []
            for a, (c, s_) in enumerate([(arb(1), arb(0)), (box[4], box[5]), (box[6], box[7])]):
                w = [sum((Lg[a][i][j] * y[j] for j in range(4)), arb(0)) for i in range(4)]
                reps.append(
                    [
                        w[0] * c - w[3] * s_,
                        w[1] * c + w[2] * s_,
                        w[2] * c - w[1] * s_,
                        w[3] * c + w[0] * s_,
                    ]
                )
            pts_box = [
                [sum((g[i][j] * x[j] for j in range(4)), arb(0)) for i in range(4)]
                for x in reps
                for g in mats
            ]
            mx = arb(0)
            sep = True
            for a in range(3):
                for b, q in enumerate(pts_box):
                    if b == 48 * a:
                        continue
                    d = abs(sum((reps[a][i] * q[i] for i in range(4)), arb(0)))
                    sep &= bool(d < 1 - arb("1e-6"))
                    if d.mid() > mx.mid():
                        mx = d
            if not corrupt and (not ok or not sep):
                continue
            min_chord = (arb(2) - arb(2) * mx).sqrt()

            # Compute exact serialized points from z_dec
            y_dec = z_dec[:4]
            reps_dec = []
            for a, (c, s_) in enumerate([(arb(1), arb(0)), (z_dec[4], z_dec[5]), (z_dec[6], z_dec[7])]):
                w = [sum((Lg[a][i][j] * y_dec[j] for j in range(4)), arb(0)) for i in range(4)]
                reps_dec.append(
                    [
                        w[0] * c - w[3] * s_,
                        w[1] * c + w[2] * s_,
                        w[2] * c - w[1] * s_,
                        w[3] * c + w[0] * s_,
                    ]
                )
            pts_dec = [
                [sum((g[i][j] * x[j] for j in range(4)), arb(0)) for i in range(4)]
                for x in reps_dec
                for g in mats
            ]

            rep = dict(
                t=13,
                N=288,
                L_so3=6,
                M_so3=144,
                group=spec,
                order=48,
                orbits=3,
                orbit_sizes=[48, 48, 48],
                orbit_decomposition="3 x 48",
                invariant_dims=e,
                invariant_dims_O=eO,
                equations=4,
                design_equations=4,
                norm_equations=3,
                square_system_size=7,
                unknowns=8,
                fixed=1,
                fixed_coords=[fx],
                construction="reduced_coordinate_twisted_fiber_octahedral_ansatz",
                basis_convention="z = (y0, y1, y2, y3, c1, s1, c2, s2) with x1 = y, x2 = g*y*(c1 + s1*k), x3 = g^2*y*(c2 + s2*k), g = (1+i+j+k)/2; 0-based fixed_coords index",
                octahedral_closure="exact_algebraic_coset_partition_of_signed_permutation_group_O",
                precision_bits=PREC_BITS,
                box_radius="2^-200",
                contraction=float(contr.upper()),
                preconditioned_residual=res.str(5),
                krawczyk_relative_radius=float(rel_rad.upper()),
                krawczyk_pass=ok,
                distinct_pass=sep,
                max_abs_inner_product=float(mx.mid()),
                min_chord_distance=round(float(min_chord.mid()), 10),
                seconds=round(time.time() - t0, 1),
                centers=centers_str,
            )
            print({k: v for k, v in rep.items() if k not in ("centers", "basis_convention")})
            print("RESULT:", "CERTIFIED t=13 N=288" if ok and sep else "REJECTED")
            if out and ok and sep:
                rep["points_mod_sign"] = [[c.mid().str(POINT_DIGITS, radius=False) for c in p] for p in pts_dec]
                assert len(rep["points_mod_sign"]) == 144
                with open(out, "w") as fo:
                    json.dump(rep, fo)
            return 0 if ok and sep else 1
    print("no solution")
    return 1


if __name__ == "__main__":
    sys.exit(
        main(
            sys.argv[1] if len(sys.argv) > 1 and sys.argv[1] != "-" else None,
            float(sys.argv[2]) if len(sys.argv) > 2 else 0.0,
        )
    )
