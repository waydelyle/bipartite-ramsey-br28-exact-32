# Exact Determination of the Bipartite Ramsey Number BR(2, 8) = 32

Unconditional proofs, independently verifiable integer counting certificates, paired-quotient biplane parity exclusions, and explicit lower-bound coloring matrices establishing the exact bipartite Ramsey number

```text
BR(2, 8) = 32
```

(the first new exact off-diagonal value `BR(2, t)` since `BR(2, 5) = 17` in 2016), together with tighter unconditional bounds on `BR(2, 6)` through `BR(2, 10)` and a full positive control for `BR(2, 5) = 17`.

![The 31 by 31 coloring for BR(2, 8) = 32](figures/diagnostic.png)

## Summary of Bounds

Here `BR(2, t)` denotes the least integer `N` such that every red-blue edge coloring of `K(N, N)` contains either a red `K(2, 2)` or a blue `K(t, t)`.

| `t` | Prior benchmark / implication | Proved here | Lower witness | Blue subsets checked |
|---:|:---|:---|:---|---:|
| 5 | 17 exact (Collins et al. 2016) | `17` exact (control) | `witnesses/w5_16.txt` (`16 x 16`) | 4,368 |
| 6 | 18 to 25 | `[18, 22]` | `witnesses/w6_17.txt` (`17 x 17`) | 12,376 |
| 7 | 25 to 35 | `[25, 26]` | `witnesses/w7_24.txt` (`24 x 24`) | 346,104 |
| 8 | 32 to 44 (lower implicit in PG(2, 5)) | **`32` exact** | `witnesses/w8_31.txt` (`31 x 31`) | 7,888,725 |
| 9 | 33 to 54 (PG(2, 5) + 1-padding) | `[34, 38]` | `witnesses/w9_33.txt` (`33 x 33`) | 38,567,100 |
| 10 | 34 to 65 (PG(2, 5) + 2-padding) | `[37, 44]` | `witnesses/w10_36.txt` (`36 x 36`) | 254,186,856 |

### Key Contributions and Attribution

- **Exact determination `BR(2, 8) = 32`.** The lower bound `BR(2, 8) >= 32` is already implicit in finite geometry via the incidence-free number `alpha_5 = 7` of `PG(2, 5)` (Ure 1996; Elvey Price, Surani, and Zhou 2018; explicitly tabulated with a construction in Heering, Metsch, Taranchuk, and Weiner, `arXiv:2605.12030v3`, Jul 2026). Our contribution settles the exact value by proving the matching unconditional upper bound `BR(2, 8) <= 32` via a 200-line integer certificate (`L(26, 15, 4, 8) >= 86`), a three-step degree descent forcing a 6-regular `32 x 32` red graph (`192` edges), and an exact GF(2) parity exclusion over all `46` paired-quotient `(16, 6, 2)` biplane completions (`0` signable).
- **Zero external table dependencies.** While the external Afzaly and McKay 64-vertex extremal girth-6 table (and Collins et al. 2016, Table 3) independently reports `189 <= z(32; 2) <= 190` (strictly below `192`), our proof is 100% unconditional and never invokes any external table.
- **Why pure Zarankiewicz bounds are insufficient.** Decoupled Zarankiewicz summation `z(N; 2) + z(N; t) < N^2` fails at every new upper bound `N = 22, 26, 32, 38, 44`: even combining exact or best-known `z(N; 2)` with the Goddard, Henning, and Oellermann (2000) LP bound `z_GHO(N; t)` leaves edge surpluses of `+10` (`N = 22`), `+19` (`N = 26`), `+23` to `+24` (`N = 32`), `+32` (`N = 38`), and `+44` (`N = 44`), and uncoupled recursive Zarankiewicz envelopes still fail by `+7` to `+23` edges across all five values. Coupling red `K(2, 2)` avoidance and blue `K(a, b)` avoidance inside a single joint rectangular recurrence is essential.
- **New lower-bound constructions for `t = 9, 10`.** `witnesses/w9_33.txt` (`PG(2, 5)` extended by a 3-edge `2 x 2` block) improves `BR(2, 9)` to `>= 34`, and `witnesses/w10_36.txt` (a 6-element Sidon Cayley graph in `Z_6 x Z_6`) improves `BR(2, 10)` to `>= 37`.

## Repository Layout

- `paper/proof.md`: Complete proof of `BR(2, 8) = 32`, certificate inference rules, Zarankiewicz comparison, and witness constructions.
- `paper/summary.md`: Concise summary of bounds, attribution, and verification receipts.
- `certificates/core.txt`: Minimal 200-line certificate for `L(26, 15, 4, 8) >= 86` (sufficient for `BR(2, 8) <= 32`).
- `certificates/proof.txt`: Full 23,952-line certificate covering `BR(2, 5)` through `BR(2, 10)`.
- `witnesses/`: All 11 lower-bound binary coloring matrices (`w5_16.txt` through `w10_36.txt`, plus `prior6.txt`, `prior7.txt`, `prior8.txt`).
- `verification/clean_audit.cpp`: Standalone C++20 verifier for `core.txt`, `proof.txt`, the `(16, 6, 2)` biplane parity exclusion (with positive synthetic control), and 3 negative certificate controls.
- `verification/clean_verify.cpp`: Standalone C++20 exhaustive witness verifier for all 11 matrices and 4 negative single-flip controls.
- `verification/planes.py`: Independent Python cross-check of the paired-quotient `(16, 6, 2)` biplane enumeration and GF(2) parity exclusion.
- `verification/certify.py`, `verification/core.py`, `verification/extend.py`, `verification/search.cpp`: Reference generator scripts for reproducing the certificates and witnesses from scratch.
- `figures/diagnostic.png` and `figures/make_diagnostic.py`: Publication figure and reproducible generation script.
- `SHA256SUMS`: Cryptographic checksums for all tracked files.

## Quick Verification

Compile and run both standalone C++20 verifiers (zero warnings under `-Wall -Wextra`):

```sh
clang++ -std=c++20 -O3 -Wall -Wextra verification/clean_audit.cpp -o verification/clean_audit
clang++ -std=c++20 -O3 -Wall -Wextra verification/clean_verify.cpp -o verification/clean_verify

./verification/clean_audit certificates
./verification/clean_verify witnesses
```

Optional cross-checks:

```sh
python3 verification/planes.py
shasum -a 256 -c SHA256SUMS
```

## License

MIT License (see [LICENSE](LICENSE)).
