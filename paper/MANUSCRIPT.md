# Twelve 384-Bit Krawczyk-Certified Equal-Weight Spherical t-Designs on S^3 (t = 13 to 47) and Equivalent SO(3) Chebyshev Designs

**Author:** Wayde Lyle (ORCID: `0009-0002-3379-4540`, Independent, Isle of Man)  
**Date:** 30 December 2026  
**Repository:** `https://github.com/waydelyle/s3-spherical-tdesigns-12-records`  
**Companion Dataset:** `waydelyle/spherical-tdesigns-krawczyk-cap-records` (`DOI: 10.5281/zenodo.25771101`, zero degree/sphere overlap)

---

## Abstract

We construct and rigorously certify twelve antipodal, equal-weight spherical `t`-designs on the unit 3-sphere `S^3 subset R^4` at odd strengths `t = 13, 21, 25, 27, 31, 33, 35, 37, 41, 43, 45, 47`, equivalently equal-weight Chebyshev-type `L`-designs on `SO(3)` at degrees `L = 6, 10, 12, 13, 15, 16, 17, 18, 20, 21, 22, 23`. All twelve designs arise as unions of orbits under dihedral-times-cyclic (`D_m x C_k`) and index-2 flip-tied (`(D_m x C_{2r}) / Z_2`) finite subgroups of `SO(4)` acting on unit quaternions, a slice of Goursat-Du Val quaternion product groups not searched in prior polyhedral-cyclic or torus catalogs. Existence and strict pairwise separation are proved in 384-bit Arb ball arithmetic via Krawczyk interval-Newton inclusion on coordinate boxes of radius `2^-200` centered directly at serialized 75-digit decimal centers (worst contraction factor `2.02e-46`, worst relative Krawczyk image radius `1.62e-15 << 1`). Every design strictly reduces the smallest known equal-weight cardinality against both established published tables (Womersley 2017; Graf 2013/2016; Elzenaar and Waldron 2025) and the open GitHub comparator `Foundation-0/quotient-lp-bounds` PR #44 (verified live at commit `06380c59c827da1294c3c5aee7d40668d15f4af8`). The headline design at `t = 13, N = 288` (`SO(3)` `L = 6, M = 144`) breaks a four-source plateau at `N = 308` (`M = 154`) via a singular-Jacobian reduced-coordinate twisted-fiber construction whose Hopf projection onto `S^2` is McLaren's 24-point improved snub cube with uniform `SO(3)` fiber size `6`. All twelve designs provide new certified upper bounds on minimum cardinality; none is proved minimal.

---

## 1. Definitions and Exact `S^3 <-> SO(3)` Equivalence

A finite set `X subset S^3 subset R^4` of `N` distinct unit vectors is an equal-weight spherical `t`-design (Delsarte, Goethals, and Seidel 1977) if for every polynomial `p` of total degree at most `t` in four real variables,

```
(1 / N) sum_{x in X} p(x) = (1 / |S^3|) integral_{S^3} p(x) d sigma(x).
```

For monomials `x_1^{2 p_1} x_2^{2 p_2} x_3^{2 p_3} x_4^{2 p_4}` with `P = p_1 + p_2 + p_3 + p_4`, any odd exponent integrates to zero by coordinate reflection, and Gaussian separation gives the exact normalized sphere moment

```
I(2 p_1, 2 p_2, 2 p_3, 2 p_4) = [prod_{i=1}^4 ((2 p_i)! / p_i!)] / [4^P (P + 1)!].
```

When `X = P union (-P)` is antipodal of size `N = 2M` (with `P` containing `M` points distinct modulo sign), every odd-degree polynomial integrates identically to zero. Identifying `x = (a, b, c, d) in S^3` with the unit quaternion `q = a + b i + c j + d k`, the double cover `S^3 -> SO(3)` sending `q -> R(q)` (`R(-q) = R(q)`) maps `P` bijectively onto an `M`-point set in `SO(3)`. Under the Peter-Weyl decomposition, even-degree spherical harmonics `H_{2l}(S^3)` restrict to the `(2l + 1)^2`-dimensional span of Wigner `D`-matrix entries `{D^l_{m, m'}(R)}` on `SO(3)`. Consequently (Graf 2013, Theorem 6.21), `X = P union (-P)` is an equal-weight antipodal `(2L + 1)`-design of size `N = 2M` on `S^3` if and only if `{R(q) : q in P}` is an equal-weight Chebyshev-type `L`-design of size `M` on `SO(3)`.

Note that unequal-weight Gauss-type quadrature rules on `SO(3)` (such as Graf 2013, Table 6.5, `L = 6, M = 116`) are not equal-weight spherical designs and are excluded from equal-weight cardinality comparisons.

---

## 2. Quaternion Product Groups and Invariant Reduction

Following Sobolev (1962), McLaren (1963), Goursat (1889), Du Val (1964), and Conway and Smith (2003), we construct antipodal designs as unions of orbits under finite subgroups `Gamma subset SO(4)` acting on unit quaternions by two-sided multiplication `x -> l x conj(r)`. Specifically, we consider groups of the form

```
Gamma = {(l, r) in L x R : chi_L(l) = chi_R(r) in Z_m} / {+-(1, 1)},
```

where `L` is a lifted cyclic or dihedral group (`C_p` or `D_p`), `R` is a cyclic group (`C_q`), and `m in {1, 2}` optionally ties the dihedral flip character on `L` to the parity character on `R` (requiring `2 | q` when `m = 2`).

Write `z = a + i d` and `v = b + i c` so that `q = z + v i` with complex imaginary unit along quaternion `k`. On `(z, v)`, the rotational subgroup acts by phase shifts `(alpha - beta, alpha + beta)` with `alpha = pi k / L_idx` and `beta = pi j / H_idx` (`m | j`), while a dihedral flip sends `(z, v) -> (-conj(v), conj(z))` followed by phases with `j === 1 (mod m)`. Including overall signs, these maps close exactly as a finite group of order `|Gamma| = 2 L_idx H_idx / m` modulo sign (for `L = D_{L_idx}`, `R = C_{H_idx}`).

By Sobolev's theorem, a `Gamma`-invariant antipodal union of `K` orbits is a `(2n + 1)`-design if and only if every `Gamma`-invariant harmonic polynomial of even degree `2k` (`1 <= k <= n`) averages to zero over the orbit representatives, weighted proportionally to orbit size. Writing `q_a = |Stab_Gamma(x_a)|` for the stabilizer order of representative `x_a` modulo sign, orbit `a` has size `|Gamma| / q_a` modulo sign, and weighting representative `x_a` by `w_a = 1 / q_a` assigns exact equal weight `1 / N` to every expanded point on `S^3`, where `N = 2 M = 2 sum_a (|Gamma| / q_a)`.

The dimension `e(k)` of `Gamma`-invariant harmonics in `H_{2k}(S^3) = V_k tensor V_k` is given by the exact character average

```
e(k) = (1 / |Gamma|) sum_{(l, r) in Gamma} U_{2k}(Re(l)) U_{2k}(Re(r)),
```

where `U_{2k}` is the Chebyshev polynomial of the second kind. In our 384-bit Arb certifiers, each `e(k)` is evaluated as a ball enclosing a unique integer (`rad < 1e-30`). For each `k` with `e(k) > 0`, we pick `e(k)` rational unit poles `p_1, ..., p_{e(k)} in S^3` and form the `Gamma`-averaged zonal harmonics `h_{k, r}(x) = (1 / |Gamma|) sum_{g in Gamma} U_{2k}(<g x, p_r>)`. Linear independence of these `e(k)` functions is proved directly in ball arithmetic by confirming that their `e(k) x e(k)` Gram matrix has determinant bounded away from zero.

### Prior Art Position of the Group Family

Group-orbit cubature (Sobolev 1962; McLaren 1963), finite subgroups of `SO(4)` via Goursat's lemma (Goursat 1889; Du Val 1964; Conway and Smith 2003), left-right `G_1 x G_2` invariant optimization on `SO(3)` (Graf and Potts 2009; Graf 2013, Ch. 6.3), orbit-union and Hopf-fiber constructions (Sloane, Hardin, and Cara 2003; Mohammadpour and Waldron 2020; `arXiv:2310.12091`), and Krawczyk interval existence proofs for spherical designs (Chen, Frommer, and Lang 2011) are all established tools. Prior large-scale `S^3`/`SO(3)` catalogs, however, concentrated on binary polyhedral left factors `2T, 2O, 2I` (Graf 2013) or cyclic, torus `P(h, k)`, and polyhedral `T(h), O(h)` families (`Foundation-0/quotient-lp-bounds` PR #44). Every one of our twelve winning constructions comes from the dihedral-times-cyclic family `D_p x C_q` or its index-2 flip-tied quotient `(D_p x C_{2r}) / Z_2`.

---

## 3. Main Results and Complete Baseline Comparison

Table 1 reports all twelve certified designs alongside separated established published baselines, the open PR #44 comparator, lower bounds, and Hopf product baselines. Total cardinality across the twelve designs is `61,984` points (`30,992` antipodal pairs).

### Table 1: Certified `S^3` / `SO(3)` Cardinality Records (`t = 13` to `47`)

| `t` (`S^3`) | `L` (`SO(3)`) | New `N` (`M`) | Pre-PR44 Published Best | Open PR #44 Best (Tag) | Delta vs Live Best | Certified Group (mod sign) | Orbit Decomposition | `DGS` LB | `PR44` LP LB | Hopf Baseline |
|---:|---:|---:|:---|:---|---:|:---|:---|---:|---:|---:|
| 13 | 6 | **288** (`144`) | 308 (W, G, EW) | 308 (`N0`, `C(22,5)`) | **-20** (-6.49%) | `D4 x C12 / Z2` | `3 x 48` | 168 | 184 | 336 |
| 21 | 10 | **1152** (`576`) | 1184 (W) | 1176 (`N1`, `P(6,1)`) | **-24** (-2.04%) | `D4 x C12 / Z2` | `12 x 48` | 572 | 655 | 1320 |
| 25 | 12 | **1904** (`952`) | 1954 (W) | 1932 (`N1`, `P(7,3)`) | **-28** (-1.45%) | `D7 x C8 / Z2` | `17 x 56` | 910 | 1058 | 2184 |
| 27 | 13 | **2240** (`1120`) | 2352 (G) | 2310 (`N1`, `P(7,5)`) | **-70** (-3.03%) | `D7 x C5` | `16 x 70` | 1120 | 1309 | 2632 |
| 31 | 15 | **3360** (`1680`) | 3552 (G) | 3456 (`N1`, `O(8)`) | **-96** (-2.78%) | `D8 x C5` | `21 x 80` | 1632 | 1926 | 3840 |
| 33 | 16 | **4248** (`2124`) | 5040 (G, inherited `t=35`) | 4416 (`N1*`, `T(8)`) | **-168** (-3.80%) | `D2 x C9` | `59 x 36` | 1938 | 2296 | 4896 |
| 35 | 17 | **4752** (`2376`) | 5040 (G) | 4968 (`N1`, `T(9)`) | **-216** (-4.35%) | `D9 x C12 / Z2` | `22 x 108` | 2280 | 2712 | 5616 |
| 37 | 18 | **5880** (`2940`) | 6600 (G, inherited `t=39`) | 6000 (`N1*`, `T(10)`) | **-120** (-2.00%) | `D7 x C20 / Z2` | `21 x 140` | 2660 | 3175 | 6840 |
| 41 | 20 | **7840** (`3920`) | 11760 (G, inherited `t=47`) | 7920 (`N1*`, `O(11)`) | **-80** (-1.01%) | `D7 x C20 / Z2` | `28 x 140` | 3542 | 4252 | 9072 |
| 43 | 21 | **8624** (`4312`) | 11760 (G, inherited `t=47`) | 8976 (`N1*`, `O(11)`) | **-352** (-3.92%) | `D11 x C7` | `28 x 154` | 4048 | 4874 | 10296 |
| 45 | 22 | **10368** (`5184`) | 11760 (G, inherited `t=47`) | 10944 (`N1*`, `O(12)`) | **-576** (-5.26%) | `D8 x C24 / Z2` | `27 x 192` | 4600 | 5551 | 12144 |
| 47 | 23 | **11328** (`5664`) | 11760 (G) | 11520 (`N1`, `O(12)`) | **-192** (-1.67%) | `D8 x C12` | `29 x 192 + 1 x 96` | 5200 | 6291 | 13248 |

### Baseline Provenance Notes

1. **Established published tables:**
   - **Womersley (2017):** `S3SD.html` (UNSW, updated 9 October 2017), symmetric antipodal `S^3` designs (`sds`) for odd `t = 1..31` (`t = 13: 308`, `21: 1184`, `25: 1954`, `27: 2440`, `31: 3642`).
   - **Graf (2013, 2016):** PhD Thesis Table 6.6 (p. 181) and online `SO3designs` table (updated 6 July 2016), equal-weight `SO(3)` Chebyshev rules lifted via `N = 2M` (`t = 13: 308`, `15: 336`, `17: 624`, `19: 720`, `23: 1344`, `27: 2352`, `29: 2520`, `31: 3552`, `35: 5040`, `39: 6600`, `47: 11760`).
   - **Elzenaar and Waldron (2025, `arXiv:2405.19353`, Table 1, p. 7):** Equal-norm `(k, k)`-designs in `R^4` giving `n_e = 154` (`N = 308`) at `k = 6` (`t = 13`), establishing a fourth independent source at `N = 308`.
   - **Sloane, Hardin, and Cara (2003, Table 1):** `S^3` designs up to `N = 100` (`t <= 8`) plus the 600-cell (`N = 120, t = 11`).
2. **Open GitHub PR comparator:** `Foundation-0/quotient-lp-bounds` PR #44 (`state: open`, head SHA `06380c59c827da1294c3c5aee7d40668d15f4af8`, updated `2026-12-29T22:16:34Z`, re-verified live via GitHub API on `2026-12-30T05:08:16Z`, with PRs #45 through #50 containing no additional `S^3` designs). In PR #44's notation, `N1` marks a strict improvement over a dedicated pre-existing row, while `N1*` marks degrees (`t = 33, 37, 41, 43, 45`) that had no dedicated pre-PR44 row and previously relied on inherited higher-strength designs from Graf. PR #44 also provides sharper unconditional linear programming lower bounds (`184` to `6291`) improving on the classical Delsarte-Goethals-Seidel (1977) Fisher-type lower bounds `2 * C((t-1)/2 + 3, 3)` (`168` to `5200`). Every design here lies between `1.57x` and `1.88x` the PR #44 LP lower bound.
3. **Hopf product baseline:** Untwisted Hopf-fiber products (see `arXiv:2310.12091`) place regular `(t + 1)`-gons over an `S^2` `((t-1)/2)`-design of size `N_{S^2}((t-1)/2)`, giving `N_{Hopf}(t) = (t + 1) N_{S^2}((t-1)/2)`. Incorporating the 276-point `S^2` 23-design certified in `Foundation-0/quotient-lp-bounds` PR #42 yields `N_{Hopf}(47) = 276 * 48 = 13,248` (updating the pre-PR42 value `278 * 48 = 13,344`). All twelve designs are strictly smaller than `N_{Hopf}(t)`.
4. **Same-size search ties at `t = 27` and `t = 47`:** During search sweeps, `D5 x C7` tied `D7 x C5` at `t = 27, N = 2240` and `D12 x C8` tied `D8 x C12` at `t = 47, N = 11328`. The designs selected, certified, and released use `D7 x C5` (`t = 27`) and `D8 x C12` (`t = 47`), which achieved better pairwise separation; all tables and ledgers report the exact certified groups consistently.

---

## 4. Special Structural Cases: `t = 13` (Twisted Snub Cube) and `t = 47` (Non-Free Orbit)

### 4.1 The `t = 13, N = 288` (`SO(3)` `L = 6, M = 144`) Construction and Exact Octahedral Closure

For `Gamma = (D4 x C12) / Z_2` (order `48` modulo sign), the invariant harmonic dimensions at degrees `2k` (`k = 0, 1, ..., 6`) are `[1, 0, 1, 0, 2, 1, 4]`. Separating by right `C_{12}` frequency `m in {0, +-6}`:
- Right weight `m = 0` contributes `[1, 0, 1, 0, 2, 1, 2]` (six nonconstant constraints depending only on the Hopf projection `pi(q) = q k conj(q) in S^2`).
- Right weight `m = +-6` survives only at `k = 6`, contributing `2` real constraints (the real and imaginary parts of `conj(z)^2 v^{10} - conj(z)^{10} v^2` summed over the three orbits).

In unreduced 3-orbit coordinates, the Jacobian is rank-deficient. Writing each projected representative on `S^2` in height `u` and azimuth `phi`, with `A + i B = (1 - u^2)^2 exp(4 i phi)` (choosing axes so a `D4` flip conjugates `phi`), the three azimuth-dependent `m = 0` constraints are sums of `A`, `u B`, and `u^2 A`. At a cyclic `O`-orbit, Newton's identities fix the elementary symmetric functions of the three squared heights `r_a = u_a^2` to `(1, 1/5, 1/105)`, so the `r_a` are positive and distinct. The vector `(A_a)` is orthogonal to `1` and `r`, hence proportional to the cyclic differences `r_b - r_c`, while `(u_a B_a)` equals `4 x y z` times the same cyclic differences up to a common sign. Thus the azimuth derivatives of the last two sums are linearly dependent, while the three pure-height moments span the height directions by a Vandermonde determinant. This accounts for the Jacobian rank loss.

To obtain a regular square system, `verification/certify_t13.py` constructs the solution fresh (without reading a floating-point seed) using the sufficient reduced twisted-fiber octahedral ansatz in 8 real variables `z = (y_0, y_1, y_2, y_3, c_1, s_1, c_2, s_2)`:

```
x_1 = y,
x_2 = g * y * (c_1 + s_1 k),
x_3 = g^2 * y * (c_2 + s_2 k),
g = (1 + i + j + k) / 2.
```

**Exact Finite-Group Closure Proof (replacing numerical overlap checks):**  
Consider the conjugation action `v -> q v conj(q)` of unit quaternions on pure imaginary quaternions `span{i, j, k} = R^3`. Under this homomorphism onto `SO(3)`:
1. The lifted dihedral group `D4` maps onto the exact order-8 subgroup of `SO(3)` preserving the unoriented `k` axis (all determinant-`+1` signed `3 x 3` permutation matrices with `|M_{3,3}| = 1`).
2. The quaternion `g = (1 + i + j + k) / 2` satisfies `g^3 = -1` (order `3` modulo sign) and conjugates `(i, j, k) -> (j, k, i)`, a 3-cycle of the coordinate axes.
3. Consequently, the three cosets `D4`, `g D4`, and `g^2 D4` (equivalently right cosets under the Hopf projection) are pairwise disjoint because they map the unoriented `k` axis to the three distinct axes `+-k`, `+-i`, `+-j`. Since `3 * 8 = 24 = |O|`, they partition the entire rotational octahedral group `O subset SO(3)` of determinant-`+1` signed permutation matrices.

In `certify_t13.py`, this finite-group closure is verified algebraically on exact integer `3 x 3` matrices (checking `|O| = 24`, determinant `+1`, exact closure under integer matrix multiplication, and ball containment of each quaternion's conjugation matrix). Because the Hopf map `q -> q k conj(q)` removes right `k`-axis phases `(c_a + s_a k)` and sends uniform measure on `S^3` to uniform measure on `S^2`, the sum over the three `D4`-orbits projects onto one exact `O`-orbit of 24 points on `S^2` (including multiplicities) with uniform `SO(3)` fiber size `6`.

Since `O`-invariant harmonics on `S^2` have dimensions `[1, 0, 0, 0, 1, 0, 1]` through degree `6` (all-odd invariants require degree at least `9`, and all-even symmetric polynomials in the squared coordinates up to degree `6` are spanned by `1`, `sum x_i^4`, and `sum x_i^6`), the six `m = 0` conditions collapse to just **2** `O`-invariant design equations at `k = 4` and `k = 6` (obtained by averaging over `O` and a 7-point right circle modulo sign, which suffices to annihilate all nonzero right weights `0 < |m| <= 6`). Together with the **2** real `m = +-6` equations at `k = 6` and the **3** unit-norm constraints (`|y|^2 = 1`, `c_1^2 + s_1^2 = 1`, `c_2^2 + s_2^2 = 1`), we obtain a **7-equation system** (`4` design constraints plus `3` norm constraints) in `8` real unknowns. Fixing the 0-based coordinate **`fixed_coords = [3]`** (`y_3`) yields a regular `7 x 7` Jacobian and a strict 384-bit Krawczyk proof (`q <= 7.51e-56`, relative image radius `6.40e-16`).

We emphasize that this octahedral twisted-fiber ansatz is a **sufficient** construction for existence at `t = 13, N = 288`; we make no classification claim that every `D4 x C12 / Z_2` solution must arise from this ansatz.

### 4.2 The Non-Free Orbit at `t = 47, N = 11,328`

At `t = 47`, `Gamma = D8 x C12` has order `192` modulo sign. Thirty free orbits would yield `2 * 30 * 192 = 11,520` points (merely tying PR #44). Our certified `N = 11,328` (`M = 5,664`) design instead places 29 representatives in generic free orbits of size `192` and the 30th representative on the 2-dimensional special stratum `(a, b, -a, -b) / sqrt(2)`, i.e., `v = -i conj(z)` in `(z, v)` coordinates. Applying the dihedral flip `(z, v) -> (-conj(v), conj(z))` gives `(-i z, i v)`, which coincides exactly with the right rotation `j = 6` in `C12`. Thus this 30th representative has cyclic stabilizer of order `q_30 = 2` modulo sign and orbit size `192 / 2 = 96`, yielding

```
M = 29 * 192 + 1 * 96 = 5,664,     N = 2M = 11,328.
```

In `certify_krawczyk.py`, the exact stabilizer subgroup and fixed-plane projector (verified to have integer trace `2`) are resolved in 384-bit Arb arithmetic, reducing the 30th orbit to `2` intrinsic coordinates (`a^2 + b^2 = 1`) and assigning weight `w_30 = 1/2` in the invariant moment equations so every expanded point on `S^3` carries exact equal weight `1 / 11,328`.

---

## 5. Rigorous 384-Bit Krawczyk Verification and Secondary Checks

### 5.1 Krawczyk Interval-Newton Certification (`certify_krawczyk.py` and `certify_t13.py`)

For each design, let `F(u) = 0` be the square system of dimension `D = E + K` (for `t = 21..47`, `E` design equations plus `K` intrinsic unit-norm equations; for `t = 13`, `4` design equations plus `3` norm equations, `D = 7`) obtained by fixing `V - D` coordinates (recorded verbatim in `fixed_coords`). After high-precision Newton refinement (`< 1e-90`), each coordinate is rounded to a **75-digit decimal string** stored in `centers_u` (or `centers` at `t = 13`). The Krawczyk proof is evaluated **directly at these exact serialized 75-digit decimal centers `c`** on the coordinate box `B = c + [-R, R]^D` with `R = 2^-200` (approx `6.223e-61`), using `384`-bit Arb ball arithmetic (`python-flint 0.9.0`).

Let `Y` be the midpoint inverse of `J(c)`, and define the rigorous upper bounds

```
d = ||Y F(c)||_inf,     q = ||I - Y J(B)||_inf.
```

Whenever `q < 1` and `d + q R < R` (equivalently relative image radius `(d + q R) / R < 1`), the Krawczyk operator `K(x) = x - Y F(x)` is a strict contraction mapping the closed box `B` into its interior, proving the existence of a unique exact root `x* in B` (within the selected fixed-coordinate slice; no claim of global uniqueness is made) and nonsingularity of `J(x)` throughout `B`. Pairwise distinctness of all `M` points modulo sign (and hence all `N = 2M` antipodal points) is verified rigorously across the entire box `B` by group invariance: comparing each representative box against all group images excludes coincidence with margin `|x . y| < 1 - 1e-9` (and `1 - 1e-6` at `t = 13`), giving certified minimum chord distances `sqrt(2 - 2 max|x . y|) >= 0.1032244897`.

### Table 2: Complete 384-Bit Krawczyk and Secondary Moment Verification Receipts

| `t` | `N` | `D` (`E + K`) | `fixed_coords` | Contraction `q` | Residual `d` (75-digit center) | Rel. Radius `(d+qR)/R` | Min Chord Dist. | 220-Bit Monomial Check (`deg = t-1`) |
|---:|---:|---:|:---|---:|---:|---:|---:|:---|
| 13 | 288 | 7 (`4+3`) | `[3]` | `7.508e-56` | `3.980e-76` | `6.395e-16` | `0.3645961771` | 455 mon., max `7.45e-62` |
| 21 | 1152 | 47 (`35+12`) | `[26]` | `1.219e-51` | `5.015e-76` | `8.059e-16` | `0.2229970118` | 1771 mon., max `3.32e-62` |
| 25 | 1904 | 67 (`50+17`) | `[44]` | `2.268e-49` | `8.086e-76` | `1.299e-15` | `0.1886380983` | 2925 mon., max `1.20e-62` |
| 27 | 2240 | 63 (`47+16`) | `[18]` | `4.935e-48` | `1.003e-75` | `1.612e-15` | `0.1869371243` | 3654 mon., max `1.49e-62` |
| 31 | 3360 | 82 (`61+21`) | `[28, 67]` | `1.676e-49` | `6.739e-76` | `1.083e-15` | `0.1522328712` | 5456 mon., max `3.75e-63` |
| 33 | 4248 | 235 (`176+59`) | `[25]` | `3.678e-47` | `5.162e-76` | `8.295e-16` | `0.1410069345` | 6545 mon., max `4.91e-63` |
| 35 | 4752 | 87 (`65+22`) | `[38]` | `1.685e-48` | `6.099e-76` | `9.800e-16` | `0.1390868812` | 7770 mon., max `2.11e-62` |
| 37 | 5880 | 83 (`62+21`) | `[31]` | `1.422e-48` | `5.511e-76` | `8.855e-16` | `0.1309329425` | 9139 mon., max `7.15e-63` |
| 41 | 7840 | 111 (`83+28`) | `[19]` | `5.873e-47` | `4.966e-76` | `7.981e-16` | `0.1140836816` | 12341 mon., max `6.88e-63` |
| 43 | 8624 | 111 (`83+28`) | `[0]` | `6.671e-47` | `4.908e-76` | `7.887e-16` | `0.1161562008` | 14190 mon., max `2.88e-63` |
| 45 | 10368 | 106 (`79+27`) | `[35, 49]` | `5.446e-47` | `6.097e-76` | `9.798e-16` | `0.1032244897` | 16215 mon., max `7.02e-63` |
| 47 | 11328 | 117 (`87+30`) | `[34]` | `2.020e-46` | `8.567e-76` | `1.377e-15` | `0.1063115766` | 18424 mon., max `5.96e-63` |

### 5.2 Secondary Residual Verifier (`verify_moments.py`) and Hostile Negative Controls (`negative_controls.py`)

To guard against any algebraic or coding error in the group-orbit reduction, `verification/verify_moments.py` reads only the explicit serialized 60-digit coordinates (`points_mod_sign`) using Python's standard library with zero group knowledge. We describe its numerical method precisely:
- **Moment evaluation:** Coordinates are converted to **220-bit fixed-point integers** (`floor(c * 2^220)`) and evaluated via fixed-point truncation (right-shifting by `220` bits after each multiplication) across all `C(t + 2, 3)` monomials of degree `t - 1` against exact rational sphere moments, enforcing a per-moment tolerance of `2^-150` (approx `7.01e-46`). Lower even degrees follow by multiplying by powers of `|x|^2 = 1`, and odd degrees vanish by antipodality. Because fixed-point truncation does not propagate explicit interval radii, `verify_moments.py` is a high-precision residual verification rather than an independent interval existence proof; the rigorous existence proof in Section 5.1 does not depend on it.
- **Separation check:** Pairwise distinctness modulo sign is screened via double-precision floating-point inner products (`max |x . y| < 1 - 1e-7`) and confirmed in 220-bit fixed-point on the closest pair.

In `verification/negative_controls.py`, 13 positive controls pass (the classical 600-cell at `t = 11, N = 120` plus all 12 designs) and all **52 hostile negative controls** are rejected:
- 600-cell `1e-12` rad rotation (`moment (0,1,0,9)` off by `3.823e-28`) and false `t = 13` claim (`moment (0,0,0,12)` off by `2.441e-04`).
- For every one of the 12 designs: single-point `1e-12` rad rotation (12/12 rejected), single-point `1 + 1e-12` norm scaling (12/12 rejected), duplicate-point replacement (12/12 rejected), and false strength bump `t -> t + 2` testing degree `t + 1` monomials (12/12 rejected, with mismatches from `1.370e-06` at `t = 13` down to `9.034e-17` at `t = 47`, confirming exact strength `t` for every design).
- Krawczyk `1e-12` center perturbations in both `certify_t13.py` and `certify_krawczyk.py` (`t = 21`) (2/2 rejected, relative image radius `1.61e+48`).

---

## 6. Scope, Nulls, Caveats, and Companion Release

- **Upper bounds only:** None of the twelve designs is proved minimal; all lie `1.57x` to `1.88x` above the unconditional LP lower bounds of PR #44.
- **Null strengths and ties:** Searches at odd strengths `t = 15 (336)`, `19 (720)`, `23 (1344)`, `29 (2520)`, and `39 (6600)` did not improve on Graf's polyhedral-cyclic constructions. At `t = 17`, `N = 600` (`T x C5`) was rediscovered independently but ties PR #44 (which holds priority) and is excluded. Even strengths on `S^3`, `S^2` designs, Thomson energies, and `S^3` Riesz energies were surveyed or unsearched and are logged transparently in `data/dead_end_ledger.csv`.
- **Single-library interval dependence:** All twelve rigorous existence proofs rely on `python-flint` (Arb) ball arithmetic. Independent direct monomial verification confirms the explicit 60-digit coordinates to `< 7.5e-62`, and all 75-digit replay centers and fixed coordinate indices are published so third-party rational or `mpmath` interval checkers can replay every Krawczyk box directly.
- **Companion release:** This work is distinct from our companion archival release `waydelyle/spherical-tdesigns-krawczyk-cap-records` (`DOI: 10.5281/zenodo.25771101`), which covers `S^4 (t = 9)`, `S^8 (t = 5)`, `S^{14} (t = 5)`, and an existence upgrade on `S^3` at `t = 9, N = 114` (zero overlap in sphere or degree with `S^3, t = 13..47`).

---

## 7. References

1. **Chen, X., Frommer, A., and Lang, B. (2011).** Computational existence proofs for spherical `t`-designs. *Numerische Mathematik* 117(2):289-305.
2. **Conway, J. H., and Smith, D. A. (2003).** *On Quaternions and Octonions: Their Geometry, Arithmetic, and Symmetry*. A K Peters, Chapter 4.
3. **Delsarte, P., Goethals, J. M., and Seidel, J. J. (1977).** Spherical codes and designs. *Geometriae Dedicata* 6(3):363-388.
4. **Du Val, P. (1964).** *Homographies, Quaternions and Rotations*. Oxford University Press.
5. **Elzenaar, A., and Waldron, S. (2025).** Spherical designs and group frames (`arXiv:2405.19353`, Table 1).
6. **Foundation-0 (2026).** `quotient-lp-bounds`, Pull Request #42 (`S^2` certified `23`-design of size `276`) and Pull Request #44 (`S^3` certified designs and LP lower bounds, open, commit `06380c59c827da1294c3c5aee7d40668d15f4af8`, updated `2026-12-29T22:16:34Z`, verified live `2026-12-30T05:08:16Z`). `https://github.com/Foundation-0/quotient-lp-bounds/pull/44`.
7. **Goursat, E. (1889).** Sur les substitutions orthogonales et les divisions regulieres de l'espace. *Annales Scientifiques de l'Ecole Normale Superieure* (3) 6:9-102.
8. **Graf, M. (2013).** *Efficient Algorithms for the Computation of Optimal Quadrature Points on Riemannian Manifolds*. PhD Thesis, TU Chemnitz (Theorem 6.21, p. 170; Table 6.6, p. 181). Online tables updated 6 July 2016: `https://www-user.tu-chemnitz.de/~potts/workgroup/graef/quadrature/index.php.en`.
9. **Graf, M., and Potts, D. (2009).** Sampling sets and quadrature formulae on the rotation group. *Numerical Functional Analysis and Optimization* 30(7-8):665-688.
10. **Lyle, W. (2026).** `spherical-tdesigns-krawczyk-cap-records`: Krawczyk-certified spherical `t`-designs on `S^3 (t = 9)`, `S^4`, `S^8`, and `S^{14}`. Zenodo `DOI: 10.5281/zenodo.25771101`.
11. **McLaren, A. D. (1963).** Optimal numerical integration on a sphere. *Mathematics of Computation* 17(84):361-383.
12. **Mohammadpour, A., and Waldron, S. (2020).** Construction of spherical designs from group orbits (`arXiv:1912.07151`).
13. **Okuda, T. / Hopf-map designs (`arXiv:2310.12091`, 2023).** Designs related through projective and Hopf maps. `https://arxiv.org/abs/2310.12091`.
14. **Sloane, N. J. A., Hardin, R. H., and Cara, P. (2003).** Spherical designs in four dimensions. *Proceedings of the IEEE Information Theory Workshop*, Paris, pp. 253-258.
15. **Sobolev, S. L. (1962).** Cubature formulas on the sphere which are invariant under transformations of finite rotation groups. *Doklady Akademii Nauk SSSR* 146(2):310-313.
16. **Womersley, R. S. (2017).** Efficient spherical designs with good geometric properties (`S3SD.html`, updated 9 October 2017). `https://web.maths.unsw.edu.au/~rsw/Sphere/EffSphDes/S3SD.html`.
