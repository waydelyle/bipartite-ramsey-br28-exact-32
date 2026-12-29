# Exact Determination of BR(2, 8) = 32 and Unconditional Bounds on BR(2, 6) through BR(2, 10)

## Main results

For integers `t >= 2`, the bipartite Ramsey number `BR(2, t)` is the smallest positive integer `N` such that every red-blue edge coloring of the complete bipartite graph `K(N, N)` contains a red `K(2, 2)` or a blue `K(t, t)`.

This repository establishes the exact value

```text
BR(2, 8) = 32,
```

the first new exact off-diagonal bipartite Ramsey number `BR(2, t)` determined since Collins, Riasanovsky, Wallace, and Radziszowski settled `BR(2, 5) = 17` in 2016, together with tighter unconditional intervals for `t = 6, 7, 9, 10` and a full positive-control verification of `BR(2, 5) = 17`.

| `t` | Prior benchmark / implication | Verified here | Lower witness | Blue subsets tested |
|---:|:---|:---|:---|---:|
| 5 | 17 exact [C] | `17` exact (control) | `witnesses/w5_16.txt` (`16 x 16`) | 4,368 |
| 6 | 18 to 25 [A, G] | `[18, 22]` | `witnesses/w6_17.txt` (`17 x 17`) | 12,376 |
| 7 | 25 to 35 [S, G] | `[25, 26]` | `witnesses/w7_24.txt` (`24 x 24`) | 346,104 |
| 8 | 32 to 44 [H, U, E, G] | **`32` exact** | `witnesses/w8_31.txt` (`31 x 31`) | 7,888,725 |
| 9 | 33 to 54 [H + padding, G] | `[34, 38]` | `witnesses/w9_33.txt` (`33 x 33`) | 38,567,100 |
| 10 | 34 to 65 [H + padding, G] | `[37, 44]` | `witnesses/w10_36.txt` (`36 x 36`) | 254,186,856 |

### Attribution and novelty

- **Implicit `BR(2, 8) >= 32` lower bound.** The `31 x 31` witness `witnesses/w8_31.txt` is the point-line incidence matrix of the projective plane `PG(2, 5)` via the Singer difference set `{0, 1, 3, 8, 12, 18} mod 31`. That its incidence-free number is `alpha_5 = 7` (hence avoiding blue `K(8, 8)` while its `C_4`-freeness avoids red `K(2, 2)`) is implicit in the projective-plane isoperimetric results of Ure (1996) and Elvey Price, Surani, and Zhou (2018), and explicitly recorded in Heering, Metsch, Taranchuk, and Weiner (`arXiv:2605.12030v3`, Jul 2026).
- **Novel unconditional upper bound `BR(2, 8) <= 32`.** The decisive new result settling `BR(2, 8) = 32` is our unconditional upper bound: a 200-line integer certificate (`certificates/core.txt`) proving `L(26, 15, 4, 8) >= 86`, followed by a three-step degree descent forcing a 6-regular `32 x 32` red graph (`192` red edges), and an exact finite enumeration of all `46` paired-quotient `(16, 6, 2)` biplane completions showing `0` are signable over `GF(2)`.
- **Non-load-bearing external cross-check.** The external Afzaly and McKay 64-vertex extremal girth-6 bipartite table (and Collins et al. 2016, Table 3) records `189 <= z(32; 2) <= 190`, which is strictly below `192`. Our proof is 100% unconditional and never invokes this external table.
- **New lower-bound witnesses for `t = 9` and `t = 10`.** Beyond the elementary `+1` diagonal padding of `PG(2, 5)` (`33` for `t = 9`, `34` for `t = 10`) and earlier published direct bounds (`29` and `32` in [A]), `witnesses/w9_33.txt` (`PG(2, 5)` plus a 3-edge `2 x 2` corner block) proves `BR(2, 9) >= 34`, and `witnesses/w10_36.txt` (a 6-element Sidon Cayley graph in `Z_6 x Z_6`) proves `BR(2, 10) >= 37`.

## Why pure Zarankiewicz bounds fail

Standard decoupled Zarankiewicz summation `z(N; 2) + z(N; t) < N^2` cannot reach any of the new upper bounds `N = 22, 26, 32, 38, 44`:

| `t` | `N` | `N^2` | `z(N; 2)` (known / cap) | `z_GHO(N; t)` (LP bound) | Pure Zarankiewicz surplus |
|---:|---:|---:|---:|---:|---:|
| 6 | 22 | 484 | 108 (cap 112) | 386 | `+10` (`+14` with cap) |
| 7 | 26 | 676 | 138 (cap 142) | 557 | `+19` (`+23` with cap) |
| 8 | 32 | 1024 | 189 to 190 (cap 194) | 858 | `+23` to `+24` (`+28` with cap) |
| 9 | 38 | 1444 | cap 247 | 1229 | `+32` |
| 10 | 44 | 1936 | cap 311 | 1669 | `+44` |

Even an uncoupled recursive convex-envelope bound on `z(N; t)` (dropping only the red `K(2, 2)` neighborhood loss cap `x <= d + m - 1` and residual upper cap `U(m - 1, n - d)`) still fails by `+9` to `+23` edges (or `+7` to `+20` with deletion averaging) across `N = 22, 26, 32, 38, 44`. Coupling both forbidden subgraphs `(K(2, 2), K(a, b))` in a single joint rectangular recurrence is essential.

## Verification summary

All proofs and lower-bound matrices are checked independently by two self-contained C++20 verifiers compiled with `clang++ -std=c++20 -O3 -Wall -Wextra` (zero warnings):

1. **Upper-bound certificates (`verification/clean_audit.cpp`):**
   - `certificates/core.txt`: `200` lines, `5,026` edge checks PASS, certifying `L(26, 15, 4, 8) >= 86` and the degree descent excluding `(31, 27, 7, 8)`.
   - Paired-quotient `(16, 6, 2)` biplane parity exclusion: `70` candidate rows, `46` completions across all three isomorphism classes (`30`, `15`, `1`), `0` signable over `GF(2)`, plus a positive synthetic control confirming the `120 x 96` GF(2) solver accepts genuinely consistent systems. Independently cross-checked by `verification/planes.py` (`70` candidate columns, `46` completions, `0` signable).
   - `certificates/proof.txt`: `23,952` lines, `1,473,816` edge checks PASS, certifying `BR(2, 5) <= 17`, `BR(2, 6) <= 22`, `BR(2, 7) <= 26`, `BR(2, 8) <= 32`, `BR(2, 9) <= 38`, and `BR(2, 10) <= 44`.
   - `3 / 3` certificate negative controls (incrementing line 200, line 100, and line 1 of `core.txt` by `+1`) REJECTED as expected.
2. **Lower-bound witnesses (`verification/clean_verify.cpp`):**
   - `11 / 11` lower-bound matrices PASS with zero group or symmetry assumptions: `w5_16.txt`, `w6_17.txt`, `w7_24.txt`, `w8_26.txt`, `w8_31.txt` (`7,888,725` 8-subsets), `w9_33.txt` (`38,567,100` 9-subsets), `w10_35.txt`, `w10_36.txt` (`254,186,856` 10-subsets), plus three auxiliary cyclic benchmarks `prior6.txt`, `prior7.txt`, and `prior8.txt`.
   - `4 / 4` witness negative controls (single-bit red and blue mutations on `w8_31.txt`, `w10_36.txt`, and `w5_16.txt`) REJECTED as expected.

See [proof.md](proof.md) for the full mathematical argument and inference rules.

## References

- [A] P. Adsawatithisakul, S. Summart, and W. Samana, Lower Bounds of Some Small Bipartite Ramsey Numbers, Current Applied Science and Technology 17 (2017), Theorems 2.1 to 2.5.
- [C] A. F. Collins, A. W. N. Riasanovsky, J. C. Wallace, and S. P. Radziszowski, Zarankiewicz Numbers and Bipartite Ramsey Numbers, 2016, Theorem 6 and Table 3 (`BR(2, 5) = 17` and `189 <= z(32; 2) <= 190` via Afzaly and McKay).
- [E] A. Elvey Price, M. Surani, and S. Zhou, The Isoperimetric Number of the Incidence Graph of PG(n, q), Electronic Journal of Combinatorics 25 (2018), doi:10.37236/6980.
- [G] W. Goddard, M. A. Henning, and O. R. Oellermann, Bipartite Ramsey Numbers and Zarankiewicz Numbers, Discrete Mathematics 219 (2000), 85-95.
- [H] P. Heering, K. Metsch, V. Taranchuk, and Z. Weiner, A note on the chromatic number of Kneser graphs on chambers of projective planes and incidence-free sets, arXiv:2605.12030v3 (Jul 2026), Table 1 and Section 4.
- [S] W. Samana and P. Intarapaiboon, Lower Bounds of Bipartite Ramsey Numbers, Proceedings of IMECS 2017, 976-978.
- [U] P. Ure, A Study of (O, n, n + 1)-Sets and Other Solutions of the Isoperimetric Problem in Finite Projective Planes, PhD thesis, 1996, doi:10.7907/jkr3-f689.
