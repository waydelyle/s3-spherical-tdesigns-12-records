# Twelve 384-Bit Krawczyk-Certified Equal-Weight Spherical t-Designs on S^3 (t = 13 to 47) and Equivalent SO(3) Chebyshev Designs

This repository provides twelve computer-assisted existence proofs and explicit 60-digit point sets for antipodal, equal-weight spherical `t`-designs on the unit 3-sphere `S^3 subset R^4` at odd strengths `t = 13, 21, 25, 27, 31, 33, 35, 37, 41, 43, 45, 47`. Under the standard double cover `S^3 -> SO(3)` (`q -> R(q)` with `R(-q) = R(q)`), each antipodal `(2L + 1)`-design of `N = 2M` points on `S^3` is equivalently an equal-weight Chebyshev-type `L`-design of `M` rotations on `SO(3)` for `L = 6, 10, 12, 13, 15, 16, 17, 18, 20, 21, 22, 23` (Graf 2013, Theorem 6.21).

Every design strictly improves the smallest known equal-weight cardinality across both established published tables (Womersley 2017; Graf 2013/2016; Elzenaar and Waldron 2025) and the open GitHub comparator `Foundation-0/quotient-lp-bounds` PR #44. All twelve constructions provide rigorous upper bounds on the minimum design size; none is proved minimal.

## Headline Results

The headline construction is at **`t = 13`, `N = 288`** (equivalently **`SO(3)` degree `L = 6`, `M = 144`**), which improves by 20 points (`-6.49%`) over the four-source plateau at `N = 308` (`M = 154`) shared by Graf (2013/2016), Womersley (2017), Elzenaar and Waldron (2025, `arXiv:2405.19353`, Table 1), and `Foundation-0/quotient-lp-bounds` PR #44. Under the Hopf map `q -> q k conj(q)`, its `288` points project onto McLaren's 24-point improved snub cube on `S^2` (a single rotational octahedral `O`-orbit forming an `S^2` 7-design) with uniform `SO(3)` fiber size `6` (`24 * 6 = 144`).

| `t` (`S^3`) | `L` (`SO(3)`) | New `N` (`M`) | Pre-PR44 Published Best | Open PR #44 Best (Tag) | Saved vs Live Best | Certified Group (mod sign) | Orbit Decomposition (mod sign) | `DGS` / `PR44 LP` LB | Hopf Product Baseline |
|---:|---:|---:|:---|:---|---:|:---|:---|---:|---:|
| 13 | 6 | **288** (`144`) | 308 (W, G, EW) | 308 (`N0`, `C(22,5)`) | **-20** (-6.49%) | `D4 x C12 / Z2` | `3 x 48` | 168 / 184 | 336 |
| 21 | 10 | **1152** (`576`) | 1184 (W) | 1176 (`N1`, `P(6,1)`) | **-24** (-2.04%) | `D4 x C12 / Z2` | `12 x 48` | 572 / 655 | 1320 |
| 25 | 12 | **1904** (`952`) | 1954 (W) | 1932 (`N1`, `P(7,3)`) | **-28** (-1.45%) | `D7 x C8 / Z2` | `17 x 56` | 910 / 1058 | 2184 |
| 27 | 13 | **2240** (`1120`) | 2352 (G) | 2310 (`N1`, `P(7,5)`) | **-70** (-3.03%) | `D7 x C5` | `16 x 70` | 1120 / 1309 | 2632 |
| 31 | 15 | **3360** (`1680`) | 3552 (G) | 3456 (`N1`, `O(8)`) | **-96** (-2.78%) | `D8 x C5` | `21 x 80` | 1632 / 1926 | 3840 |
| 33 | 16 | **4248** (`2124`) | 5040 (G, inherited `t=35`) | 4416 (`N1*`, `T(8)`) | **-168** (-3.80%) | `D2 x C9` | `59 x 36` | 1938 / 2296 | 4896 |
| 35 | 17 | **4752** (`2376`) | 5040 (G) | 4968 (`N1`, `T(9)`) | **-216** (-4.35%) | `D9 x C12 / Z2` | `22 x 108` | 2280 / 2712 | 5616 |
| 37 | 18 | **5880** (`2940`) | 6600 (G, inherited `t=39`) | 6000 (`N1*`, `T(10)`) | **-120** (-2.00%) | `D7 x C20 / Z2` | `21 x 140` | 2660 / 3175 | 6840 |
| 41 | 20 | **7840** (`3920`) | 11760 (G, inherited `t=47`) | 7920 (`N1*`, `O(11)`) | **-80** (-1.01%) | `D7 x C20 / Z2` | `28 x 140` | 3542 / 4252 | 9072 |
| 43 | 21 | **8624** (`4312`) | 11760 (G, inherited `t=47`) | 8976 (`N1*`, `O(11)`) | **-352** (-3.92%) | `D11 x C7` | `28 x 154` | 4048 / 4874 | 10296 |
| 45 | 22 | **10368** (`5184`) | 11760 (G, inherited `t=47`) | 10944 (`N1*`, `O(12)`) | **-576** (-5.26%) | `D8 x C24 / Z2` | `27 x 192` | 4600 / 5551 | 12144 |
| 47 | 23 | **11328** (`5664`) | 11760 (G) | 11520 (`N1`, `O(12)`) | **-192** (-1.67%) | `D8 x C12` | `29 x 192 + 1 x 96` | 5200 / 6291 | 13248 |

Notes on baselines and structure:
- **Abbreviations:** `W` = Womersley (2017, `S3SD.html`); `G` = Graf (2013 PhD Thesis Table 6.6 / 2016 `SO(3)` Chebyshev table, lifted via `N = 2M`); `EW` = Elzenaar and Waldron (2025, `arXiv:2405.19353`, Table 1, lifted via `N = 2 n_e`); `PR44` = `Foundation-0/quotient-lp-bounds` PR #44 (open, commit `06380c59c827da1294c3c5aee7d40668d15f4af8`, updated `2026-12-29T22:16:34Z`, checked live via GitHub API on `2026-12-30T05:08:16Z`). In PR #44, `N1` denotes a strict improvement over a dedicated prior row, while `N1*` marks strengths (`t = 33, 37, 41, 43, 45`) that previously relied on inherited higher-strength rules from Graf. Graf's smaller Gauss-type rules (Thesis Table 6.5, e.g., `L = 6, M = 116`) use unequal weights and are not spherical designs.
- **Hopf product baseline at `t = 47`:** Updated to `13,248 = 276 * 48` using the 276-point `S^2` 23-design certified in `Foundation-0/quotient-lp-bounds` PR #42 (superseding `278 * 48 = 13,344`).
- **Non-free orbit at `t = 47`:** The `D8 x C12` design (`|Gamma| = 192` modulo sign) consists of `29` free orbits of size `192` plus `1` special-stratum orbit of size `96` (`M = 29 * 192 + 96 = 5,664`, `N = 11,328`). Its 30th representative lies on the 2D fixed plane `(a, b, -a, -b) / sqrt(2)` with cyclic stabilizer of order `2` modulo sign and receives orbit weight `1/2` in the invariant moment equations so every expanded point on `S^3` carries exact equal weight `1 / 11,328`.
- **Certified groups at `t = 27` and `t = 47`:** Search sweeps also encountered same-size ties at `D5 x C7` (`t = 27`) and `D12 x C8` (`t = 47`). The designs selected, certified, and shipped here use `D7 x C5` (`t = 27`) and `D8 x C12` (`t = 47`), consistent across `data/records.csv`, `data/dead_end_ledger.csv`, `certificates/`, and `paper/MANUSCRIPT.md`.
- **Nulls and ties:** No improvement was found at `t = 15 (336)`, `t = 19 (720)`, `t = 23 (1344)`, `t = 29 (2520)`, or `t = 39 (6600)`. At `t = 17`, `N = 600` (`T x C5`) was found independently but ties PR #44 (which has priority) and is excluded from the 12 claimed records. Full details are in [data/dead_end_ledger.csv](data/dead_end_ledger.csv).

## Figures

![Normalized sizes and cardinality reductions across odd strengths t = 13..47](figures/s3_design_records.png)

![Hopf projection of the t = 13 (N = 288) design onto McLaren's 24-point snub cube and 384-bit Krawczyk verification margins](figures/t13_hopf_and_krawczyk.png)

## Verification Architecture

1. **Primary 384-bit Arb Krawczyk existence proofs (`verification/certify_krawczyk.py` and `verification/certify_t13.py`):**
   - Uses `python-flint` (`arb` ball arithmetic at `384`-bit working precision).
   - For the 11 ordinary designs (`t = 21..47`), `certify_krawczyk.py` proves the dimension `e(k)` of `Gamma`-invariant degree-`2k` harmonics via exact character averages, proves linear independence of rational zonal poles via nonsingular Gram matrices, resolves both free and non-free (stabilizer order `q > 1`) orbit strata, rounds the refined intrinsic coordinates to 75-digit decimal centers (`centers_u`), and certifies strict Krawczyk inclusion on a coordinate box of radius `R = 2^-200` centered directly at those exact serialized decimal centers, together with rigorous pairwise point separation across the entire box. All 11 JSON files share an identical 30-key schema.
   - For the singular `t = 13, N = 288` case, `certify_t13.py` performs a separate fresh reduced-coordinate twisted-fiber construction (not reading a floating-point seed file) in 8 real variables `z = (y_0, y_1, y_2, y_3, c_1, s_1, c_2, s_2)` with `x_1 = y`, `x_2 = g y (c_1 + s_1 k)`, `x_3 = g^2 y (c_2 + s_2 k)` and `g = (1 + i + j + k)/2`. Octahedral closure `O = D4 union g D4 union g^2 D4` is verified algebraically via exact integer `3x3` signed permutation matrices (replacing any numerical near-coincidence check). Fixing 0-based coordinate **`fixed_coords = [3]`** (`y_3`) yields a regular `7 x 7` system (`4` design equations plus `3` unit-norm constraints) that passes 384-bit Krawczyk certification with contraction `q <= 7.51e-56` and relative image radius `(d + q R) / R <= 6.40e-16`.
   - Across all 12 designs: contraction `q <= 2.02e-46`, preconditioned residual at serialized 75-digit centers `d <= 1.01e-75`, and relative Krawczyk image radius `(d + q R) / R <= 1.62e-15 << 1`.

2. **Secondary zero-dependency residual check (`verification/verify_moments.py`):**
   - Uses Python's standard library only (`json`, `fractions`), with zero knowledge of symmetry groups or zonal harmonics.
   - Evaluates all degree-`(t - 1)` monomial moments on the explicit 60-digit points using **220-bit fixed-point integer truncation** against exact rational sphere averages (per-moment tolerance `2^-150`, approx `7.01e-46`, without explicit interval-radius propagation) and screens pairwise distinctness modulo sign using a **double-precision floating-point separation check** (`max |x.y| < 1 - 1e-7`, confirmed in fixed-point on the closest pair).
   - Across all 12 designs, all degree-`(t - 1)` monomials pass with worst residual `<= 7.45e-62`. The rigorous existence and separation proofs reside in the 384-bit Arb Krawczyk certifiers and do not depend on `verify_moments.py`.

3. **Positive and hostile negative controls (`verification/negative_controls.py`):**
   - Verifies the classical 600-cell (`t = 11, N = 120` PASS; `1e-12` rotation REJECTED; false `t = 13` REJECTED).
   - Tests all 12 designs unaltered (12/12 PASS) and against 4 hostile perturbations each (48/48 REJECTED): single-point `1e-12` rad rotation, single-point `1 + 1e-12` norm scaling, duplicate-point replacement, and strength-bump false claims (`t -> t + 2`, proving exact strength `t`).
   - Tests `1e-12` center perturbations in both `certify_t13.py` and `certify_krawczyk.py` (`t = 21`) (2/2 REJECTED).

## Reproducing All Checks

```bash
# 1. Verify file integrity manifest
shasum -a 256 -c SHA256SUMS

# 2. Run zero-dependency secondary moment verifier and all 52 hostile negative controls
python3 verification/verify_all.py

# 3. Re-run full 384-bit Arb Krawczyk existence proofs across all 12 designs (requires python-flint)
pip install python-flint
python3 verification/verify_all.py --krawczyk

# 4. Regenerate figures (requires numpy, matplotlib, pillow)
python3 figures/generate_figures.py
```

## Repository Contents

- [paper/MANUSCRIPT.md](paper/MANUSCRIPT.md): Full technical paper with exact finite-group proofs, rank-loss analysis at `t = 13`, orbit structure, full baseline comparison, and references.
- `certificates/s3_t*_N*.json`: All 12 uniform 384-bit Krawczyk JSON certificates with 75-digit replayable box centers and 60-digit explicit points (one per antipodal pair; 30,992 pairs / 61,984 total points).
- [data/records.csv](data/records.csv): Complete machine-readable summary table of all 12 designs, baselines, LP bounds, Hopf baselines, and Krawczyk metrics.
- [data/dead_end_ledger.csv](data/dead_end_ledger.csv): Complete ledger of searched strengths, nulls, ties, and unsearched targets.
- `data/witnesses/s3_t*_N*.json`: Double-precision starting representatives for the 11 ordinary designs used as inputs to `certify_krawczyk.py`.
- `verification/`: `certify_krawczyk.py`, `certify_t13.py`, `verify_moments.py`, `negative_controls.py`, and `verify_all.py`.
- `figures/`: `s3_design_records.png`, `t13_hopf_and_krawczyk.png`, and `generate_figures.py`.
- [SHA256SUMS](SHA256SUMS), [.zenodo.json](.zenodo.json), [LICENSE](LICENSE) (MIT).

## Related Work and Companion Release

This release is a companion to [`waydelyle/spherical-tdesigns-krawczyk-cap-records`](https://github.com/waydelyle/spherical-tdesigns-krawczyk-cap-records) (`DOI: 10.5281/zenodo.25771101`), which certifies spherical designs on `S^4 (t = 9)`, `S^8 (t = 5)`, `S^{14} (t = 5)`, and an existence upgrade on `S^3` at `t = 9, N = 114`. There is zero overlap in sphere or strength degree between that release (`S^3` at `t = 9` and higher spheres) and the twelve `S^3` designs (`t = 13` through `t = 47`) presented here.

## License

MIT License. See [LICENSE](LICENSE).
