# Exact Determination of BR(2, 8) = 32 and Unconditional Upper Bounds for BR(2, 6) through BR(2, 10)

Let `BR(2, t)` be the least positive integer `N` such that every red-blue edge coloring of the complete bipartite graph `K(N, N)` contains either a red `K(2, 2)` or a blue `K(t, t)`. Represent a two-coloring as an `N` by `N` binary matrix with `1` for red and `0` for blue. A matrix is valid for `(m, n, a, b)` if it has `m` rows, `n` columns, no red `2` by `2` all-ones submatrix, and no blue `a` by `b` all-zeros submatrix (`a` rows and `b` columns). Orientation matters whenever `m != n` or `a != b`; transposition exchanges `(m, n, a, b)` with `(n, m, b, a)`.

This document gives the complete unconditional proof of `BR(2, 8) = 32`, together with the verification rules for the full certificate establishing `BR(2, 5) <= 17`, `BR(2, 6) <= 22`, `BR(2, 7) <= 26`, `BR(2, 8) <= 32`, `BR(2, 9) <= 38`, and `BR(2, 10) <= 44`, and the constructions for the new lower-bound witnesses `BR(2, 9) >= 34` and `BR(2, 10) >= 37`.

## 1. Lower bound BR(2, 8) >= 32 and literature attribution

Index rows and columns by `Z / 31Z`, and color `(i, j)` red if `(j - i) mod 31` lies in the Singer difference set `{0, 1, 3, 8, 12, 18}` of the projective plane `PG(2, 5)`. Its `30` ordered nonzero differences cover every nonzero residue modulo `31` exactly once, so every pair of distinct columns shares exactly one red row (`186` red edges in total, no red `K(2, 2)`). Exhaustive enumeration over all `C(31, 8) = 7,888,725` eight-column subsets in `witnesses/w8_31.txt` yields the exact distribution of common blue rows (`0` through `7`):

```text
0: 9,300
1: 0
2: 372,000
3: 1,302,000
4: 2,938,800
5: 2,522,625
6: 697,500
7: 46,500
8: 0
```

No eight columns share eight blue rows, so `BR(2, 8) >= 32`.

**Attribution.** This `31` by `31` lower bound is already implicit in finite geometry: the incidence-free number of `PG(2, 5)` is `alpha_5 = 7`, established via the isoperimetric problem in projective planes by Ure (1996) and Elvey Price, Surani, and Zhou (2018), and explicitly tabulated with an elementary construction by Heering, Metsch, Taranchuk, and Weiner (`arXiv:2605.12030v3`, Jul 2026). Because the incidence graph of `PG(2, 5)` is `C_4`-free, `alpha_5 = 7` implies `BR(2, 8) >= 32`. The new contributions of this work are (i) the unconditional upper bound `BR(2, 8) <= 32`, which matches this lower bound and settles `BR(2, 8) = 32` exactly, (ii) the tighter unconditional upper bounds for `t = 6, 7, 9, 10`, and (iii) the genuinely new lower-bound witnesses `witnesses/w9_33.txt` (`BR(2, 9) >= 34`) and `witnesses/w10_36.txt` (`BR(2, 10) >= 37`).

## 2. Unconditional upper bound BR(2, 8) <= 32 in four steps

1. **Compact certificate core.** The 200-line integer certificate `certificates/core.txt` proves (via the elementary inference rules in Section 4) that any valid `(26, 15, 4, 8)` matrix requires at least `86` red edges: `L(26, 15, 4, 8) >= 86`. Every line depends only on previously certified smaller states or elementary base cases.
2. **Elimination of `(27, 15, 4, 8)` and `(28, 15, 4, 8)`.** Any valid `(27, 15, 4, 8)` matrix with `E` red edges has `27` valid single-row deletions, each a `(26, 15, 4, 8)` matrix with at least `86` red edges. Summing over all `27` deletions gives `26 E >= 27 * 86 = 2322`, hence `E >= 90`. With `90` red edges distributed across `27` rows, the minimum possible sum of `C(d_i, 2)` is attained by `18` rows of degree `3` and `9` rows of degree `4`, giving `18 * 3 + 9 * 6 = 108` red column pairs. Only `C(15, 2) = 105` column pairs exist, and red `K(2, 2)` avoidance forbids any pair from repeating. Therefore `U(27, 15) = 89` (`26 * 89 = 2314 < 2322`), so no valid `(27, 15, 4, 8)` matrix exists, and consequently no valid `(28, 15, 4, 8)` matrix exists.
3. **Row-degree descent from `(31, 27, 7, 8)`.** In any putative valid `(31, 27, 7, 8)` matrix, select a row of red degree at most `5`, delete that row, and restrict to `22` of its blue columns. Any blue `6` by `8` in the remaining `(30, 22)` submatrix would extend with the deleted row to a blue `7` by `8`, so the residual submatrix must be a valid `(30, 22, 6, 8)` matrix. Repeating twice yields a valid `(28, 15, 4, 8)` matrix, contradicting Step 2. At each step, the existence of a row of degree at most `d` follows immediately because every row having degree at least `d + 1` would produce more red column pairs than exist (`U(31, 27) = 163 < 31 * 6 = 186`, `U(30, 22) = 132 < 30 * 5 = 150`, `U(29, 18) = 109 < 29 * 4 = 116`):

| Rows | Columns | Blue target | Selected degree at most | Pairs if all exceed it | Available pairs |
|---:|---:|:---:|---:|---:|---:|
| 31 | 27 | 7 by 8 | 5 | 465 | 351 |
| 30 | 22 | 6 by 8 | 4 | 300 | 231 |
| 29 | 18 | 5 by 8 | 3 | 174 | 153 |
| 28 | 15 | 4 by 8 | impossible | | |

4. **Reduction to a 6-regular `32` by `32` matrix.** Suppose a valid `(32, 32, 8, 8)` matrix exists. Deleting any row of red degree at most `5` and keeping `27` of its blue columns would produce a valid `(31, 27, 7, 8)` matrix, contradicting Step 3. By transposition, every row and every column has red degree at least `6`. On the other hand, a row of red degree `7` would meet at least `7 * 5 = 35` distinct other rows through its red columns (because every column has degree at least `6` and no pair of rows shares two red columns), which exceeds the `31` other available rows. Hence every row and every column has red degree exactly `6` (`192` red edges in total).

**Non-load-bearing external cross-check.** The external Afzaly and McKay extremal girth-6 bipartite table (and Collins, Riasanovsky, Wallace, and Radziszowski 2016, Table 3) records `189 <= z(32; 2) <= 190` on `64` vertices (`32` by `32`), which is already strictly below the `192` red edges required by Step 4. However, the proof presented here is 100% unconditional and never invokes this or any other external table: the 6-regular case is eliminated directly and self-containedly in Section 3.

## 3. Unconditional exclusion of the 6-regular 32 by 32 case

Let `M` be the `32` by `32` red incidence matrix from Step 4. Every row has degree `6` and shares at most one red column with any other row, so each row meets `6 * 5 = 30` distinct other rows and misses exactly one other row. These missed pairs form a fixed-point-free involution (perfect matching) `P` on the rows, and symmetrically a perfect matching `Q` on the columns. Letting `P` and `Q` also denote their permutation matrices and `J` the `32` by `32` all-ones matrix,

```text
M M^T = 5 I + J - P
M^T M = 5 I + J - Q.
```

Since `M` is 6-regular, `M J = J M = 6 J`. Comparing `(M M^T) M = M (M^T M)` gives `P M = M Q`. Ordering the `32` rows into `16` matched pairs of `P` and the `32` columns into `16` matched pairs of `Q` partitions `M` into `16` by `16` blocks of size `2` by `2`. The relation `P M = M Q` forces every `2` by `2` block to be invariant under swapping both rows and columns, so each block has equal diagonal entries and equal off-diagonal entries. An all-ones `2` by `2` block is forbidden by red `K(2, 2)` avoidance. Thus every nonzero `2` by `2` block is either the identity matrix `I_2` (sign `0`) or the swap matrix `S_2` (sign `1`).

Collapse each nonzero block to `1` and each zero block to `0` to form the `16` by `16` quotient matrix `B`. Every row and column of `B` has weight `6`. For any two distinct quotient rows `a` and `b`, the four pairs of original rows between group `a` and group `b` each share exactly one red column in `M`, whereas each shared `1`-column of `B` contributes two such common-neighbor pairs (one for each row in group `a` paired with a unique row in group `b`). Therefore every pair of distinct rows of `B` intersects in exactly `2` columns, and symmetrically every pair of distinct columns of `B` intersects in exactly `2` rows: `B` is the incidence matrix of a symmetric `(16, 6, 2)` biplane.

Distinguish column `0` of `B` and label its `6` incident rows `0..5`. Each of the remaining `15` columns meets column `0` in `2` of these `6` rows, and no pair of rows can meet twice outside column `0`, so columns `1..15` are canonically indexed by the `C(6, 2) = 15` unordered pairs of `{0..5}`. Every remaining row `6..15` has weight `6` supported on columns `1..15` and must intersect each of rows `0..5` in exactly `2` columns; geometrically, it corresponds to a 2-regular graph on `6` vertices (either `C_6`, of which there are `60`, or `C_3 + C_3`, of which there are `10`), yielding exactly `70` candidate rows.

Choosing `10` rows from these `70` candidates with all pairwise intersections of size `2`, ordered by increasing candidate index (removing row permutations of rows `6..15`), yields exactly `46` completions. Across the three isomorphism classes of `(16, 6, 2)` biplanes, these `46` completions partition by their `(C_3 + C_3, C_6)` Hussain invariant counts (summed over all `16` distinguished columns) as:

- `(64, 96)`: `30` completions
- `(96, 64)`: `15` completions
- `(160, 0)`: `1` completion

Finally, attach a binary variable `x_{i, j} in GF(2)` to each of the `96` occupied blocks `(i, j)` of `B` (`0` for `I_2`, `1` for `S_2`). For every unordered pair `{a, b}` of distinct quotient rows, let `{j_1, j_2}` be their two shared columns in `B`. The induced block products in `M M^T` at `(a, b)` are two `2` by `2` permutation matrices whose sum must equal `J_2` (each original row in pair `a` meets each original row in pair `b` exactly once, never twice). Two `2` by `2` permutation matrices sum to `J_2` if and only if one is `I_2` and the other is `S_2`, which holds if and only if

```text
x_{a, j_1} + x_{b, j_1} + x_{a, j_2} + x_{b, j_2} = 1  (mod 2).
```

This defines a linear system of `C(16, 2) = 120` equations in `96` variables over `GF(2)`. Both the standalone C++20 augmented-matrix elimination in `verification/clean_audit.cpp` and the independent Python transposed elimination in `verification/planes.py` confirm that **all `46` completions are inconsistent (`0` signable)**. A positive synthetic control in `verification/clean_audit.cpp` verifies that the same `120` by `96` GF(2) solver accepts genuinely consistent right-hand sides `b = A x`. Therefore no 6-regular `K(2, 2)`-free `32` by `32` matrix exists, proving `BR(2, 8) <= 32` and hence `BR(2, 8) = 32`.

## 4. Why pure Zarankiewicz summation is insufficient

A classical strategy for bounding bipartite Ramsey numbers is the pure Zarankiewicz sum inequality `z(N; 2) + z(N; t) < N^2`, which bounds the red `K(2, 2)`-free edges and blue `K(t, t)`-free edges independently (used, for example, by Goddard, Henning, and Oellermann 2000, and by Collins, Riasanovsky, Wallace, and Radziszowski 2016 for `BR(2, 5) = 17` after exhaustive computation of `z(17; 5) <= 213`).

At every new upper bound proved here (`N = 22, 26, 32, 38, 44`), pure Zarankiewicz summation fails by a wide margin:

- Using the Goddard, Henning, and Oellermann (2000) LP upper bound `z_GHO(N; t)` together with exact or best-known `z(N; 2)` (`z(22; 2) = 108`, `z(26; 2) = 138`, `189 <= z(32; 2) <= 190`, and elementary caps `U(38, 38) = 247`, `U(44, 44) = 311`), the sum `z(N; 2) + z_GHO(N; t)` exceeds `N^2` by **`+10` edges at `N = 22`** (`108 + 386 = 494 > 484`), **`+19` edges at `N = 26`** (`138 + 557 = 695 > 676`), **`+23` to `+24` edges at `N = 32`** (`189 + 858 = 1047` and `190 + 858 = 1048 > 1024`), **`+32` edges at `N = 38`** (`247 + 1229 = 1476 > 1444`), and **`+44` edges at `N = 44`** (`311 + 1669 = 1980 > 1936`). With elementary caps `U(N, N)` throughout, the surpluses are `+14, +23, +28, +32, +44`.
- Even if one upgrades the pure Zarankiewicz side to the uncoupled recursive convex-envelope bound (keeping the exact second-moment column-degree identity and rectangular recursion, but omitting the red `K(2, 2)` neighborhood cap `x <= d + m - 1` and residual upper cap `U(m - 1, n - d)`), `U(N, N) + z_uncoupled(N; t) - N^2` still fails by `+9, +16, +17, +16, +23` edges (or `+7, +14, +15, +14, +20` with deletion averaging) across `N = 22, 26, 32, 38, 44`.

Coupling red `K(2, 2)` avoidance and blue `K(a, b)` avoidance inside a single joint rectangular recurrence is therefore essential to achieve `N = 22, 26, 32, 38, 44`.

## 5. Inference rules for the integer counting certificates

Each line of `certificates/core.txt` or `certificates/proof.txt` consists of five integers `m n a b L`, asserting that every valid `(m, n, a, b)` matrix has at least `L` red edges. The sentinel value `10000` exceeds `44^2 = 1936` and denotes impossibility. Before reading any line, the verifier initializes all unproven bounds to `0` and sets only the elementary base cases `L(m, n, 1, b) = m (n - b + 1)` and `L(m, n, a, 1) = n (m - a + 1)`. Every proved entry is stored symmetrically for `(m, n, a, b)` and `(n, m, b, a)`.

### Safe upper caps `U(m, n) >= z(m, n; 2, 2)`

For `e` edges in `k` bins, let `P(k, e)` be the minimum possible sum of `C(d_i, 2)`, attained when all bin counts differ by at most `1`: writing `e = q k + r` with `0 <= r < k`, `P(k, e) = (k - r) C(q, 2) + r C(q + 1, 2)`. With `U(0, n) = U(m, 0) = 0`, `U(m, n)` is the largest integer `e` satisfying:

```text
2 P(m, e) <= n (n - 1),       2 P(n, e) <= m (m - 1),
(m - 1) e <= m U(m - 1, n),   (n - 1) e <= n U(m, n - 1).
```

These caps depend solely on red `K(2, 2)` avoidance and require no external tables.

### Excluding an edge count `e` for `(m, n, a, b)`

To certify a line `m n a b L`, the verifier tests every integer `e` from `0` through `min(L - 1, U(m, n))` and checks that `e` is impossible using only already-certified bounds on strictly smaller matrices:

1. **Deletion averaging.** If `(m - 1) e < m L(m - 1, n, a, b)` or `(n - 1) e < n L(m, n - 1, a, b)`, then `e` is excluded.
2. **Feasible focal degrees and coupled residual bounds.** Fix a focal row of red degree `d in [0, n]`. Deleting this row alone leaves `e - d` red edges in an `(m - 1, n, a, b)` matrix, requiring `L(m - 1, n, a, b) <= e - d <= U(m - 1, n)`. Deleting this row together with its `d` red columns leaves a valid `(m - 1, n - d, a - 1, b)` matrix (since all `n - d` remaining columns are blue in the focal row). Let `x` be the number of red edges removed. If `d = 0`, then `x = 0`. If `d > 0`, every other row shares at most one red column with the focal row (by red `K(2, 2)` avoidance), so `x <= d + m - 1`; meanwhile, if every column has red degree at least `min_c`, then `x >= max(d, d * min_c)`. The residual red count `keep = e - x` must satisfy `L(m - 1, n - d, a - 1, b) <= keep <= U(m - 1, n - d)`. Retain `d` with cost `g(d) = min keep` over all feasible `x`, and discard `d` if none exists.
3. **Min-degree fixed-point tightening.** Repeat Step 2 symmetrically for columns using `min_r`. Raise `min_r` and `min_c` to the smallest surviving row and column degrees until stable. If either feasible degree set becomes empty, `e` is excluded.
4. **Exact integer dynamic program over degree multisets.** Let `c_j` be the red column degrees. Summing the actual residual edge count over all `m` focal rows counts each red edge in column `j` exactly `m - c_j` times, so

```text
sum_{i=1}^m g(d_i) <= sum_{j=1}^n c_j (m - c_j) = m e - sum_{j=1}^n c_j^2 <= (m - 1) e - 2 P(n, e).
```

The verifier runs an exact unpruned integer dynamic program computing the minimum possible value of `sum_{i=1}^m g(d_i)` over all `m`-tuples of surviving row degrees summing to `e`, and symmetrically over all `n`-tuples of surviving column degrees summing to `e`. If either minimum exceeds its upper budget, `e` is excluded.

If any `e <= min(L - 1, U(m, n))` survives, the verifier rejects the entire certificate. The certificate generator `verification/certify.py` uses a rational lower convex-envelope relaxation; the independent C++20 verifier `verification/clean_audit.cpp` imports none of the generator code and checks every line from scratch using exact integer dynamic programming.

## 6. New lower-bound witnesses for BR(2, 9) and BR(2, 10)

- **`BR(2, 9) >= 34` (`witnesses/w9_33.txt`).** Take the `31` by `31` `PG(2, 5)` matrix `witnesses/w8_31.txt` and adjoin two new rows and two new columns forming a `2` by `2` corner block with `3` red edges (`11` on row `31`, `10` on row `32`) and all cross edges blue (`189` red edges total). The `2` by `2` block contains no red `K(2, 2)`, and any `9` by `9` blue submatrix would contain at least `8` rows and `8` columns from the `31` by `31` block (since at most one new row and one new column can avoid the `3` red corner edges simultaneously), impossible because `w8_31.txt` avoids blue `K(8, 8)`. Exhaustive verification over all `C(33, 9) = 38,567,100` nine-column subsets confirms maximum red intersection `1` and maximum common blue rows `8`.
- **`BR(2, 10) >= 37` (`witnesses/w10_36.txt`).** In the abelian group `Z_6 x Z_6` (order `36`, encoding `(x, y)` as `x + 6 y`), the 6-element Sidon set `{(0, 0), (1, 0), (0, 1), (2, 1), (2, 3), (3, 5)}` (corresponding to indices `{0, 1, 6, 8, 20, 33}`) defines a 6-regular `36` by `36` bipartite Cayley graph with `216` red edges. Exhaustive verification over all `C(36, 10) = 254,186,856` ten-column subsets confirms maximum red intersection `1` and maximum common blue rows `9`.

## 7. Independent reproduction

From the repository root, compile and run both standalone C++20 verifiers with zero compiler warnings:

```sh
clang++ -std=c++20 -O3 -Wall -Wextra verification/clean_audit.cpp -o verification/clean_audit
clang++ -std=c++20 -O3 -Wall -Wextra verification/clean_verify.cpp -o verification/clean_verify
./verification/clean_audit certificates
./verification/clean_verify witnesses
```

An independent Python cross-check of the paired-quotient biplane exclusion is also provided:

```sh
python3 verification/planes.py
```
