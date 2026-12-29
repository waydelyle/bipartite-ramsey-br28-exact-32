#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

static constexpr int MAXN = 44;
static constexpr int MAXT = 10;
static constexpr int INF_CLAIM = 10000;

// Closed-form minimum sum of C(d_i, 2) over k bins with total sum e
static int min_pairs_closed(int k, int e) {
    int q = e / k;
    int r = e % k;
    return (k - r) * (q * (q - 1) / 2) + r * ((q + 1) * q / 2);
}

struct CleanChecker {
    int U[MAXN + 1][MAXN + 1]{};
    int L[MAXN + 1][MAXN + 1][MAXT + 1][MAXT + 1]{};
    long long edge_checks = 0;

    void reset() {
        edge_checks = 0;
        for (int i = 0; i <= MAXN; ++i) {
            for (int j = 0; j <= MAXN; ++j) {
                U[i][j] = 0;
                for (int a = 0; a <= MAXT; ++a) {
                    for (int b = 0; b <= MAXT; ++b) {
                        L[i][j][a][b] = 0;
                    }
                }
            }
        }
        // Compute safe upper caps U(m, n) >= z(m, n; 2, 2)
        for (int m = 1; m <= MAXN; ++m) {
            for (int n = 1; n <= MAXN; ++n) {
                int best = 0;
                for (int e = 0; e <= m * n; ++e) {
                    bool ok_pairs = (2 * min_pairs_closed(m, e) <= n * (n - 1)) &&
                                    (2 * min_pairs_closed(n, e) <= m * (m - 1));
                    bool ok_del = ((m - 1) * e <= m * U[m - 1][n]) &&
                                  ((n - 1) * e <= n * U[m][n - 1]);
                    if (ok_pairs && ok_del) {
                        best = e;
                    } else {
                        break;
                    }
                }
                U[m][n] = best;
            }
        }
        // Elementary base cases for a = 1 or b = 1
        for (int m = 1; m <= MAXN; ++m) {
            for (int n = 1; n <= MAXN; ++n) {
                for (int b = 1; b <= min(MAXT, n); ++b) {
                    L[m][n][1][b] = m * (n - b + 1);
                }
                for (int a = 1; a <= min(MAXT, m); ++a) {
                    L[m][n][a][1] = n * (m - a + 1);
                }
            }
        }
    }

    // Compute valid (degree, min_residual_edges) pairs for rows of (m, n, a, b)
    vector<pair<int, int>> feasible_degrees(int m, int n, int a, int b, int e, int min_other_deg) const {
        vector<pair<int, int>> res;
        int L_del = L[m - 1][n][a][b];
        int U_del = U[m - 1][n];
        for (int d = 0; d <= n; ++d) {
            int rem = e - d;
            if (rem < L_del || rem > U_del) continue;
            int min_keep = numeric_limits<int>::max();
            int L_res = L[m - 1][n - d][a - 1][b];
            int U_res = U[m - 1][n - d];
            int x_lo = (d == 0) ? 0 : max(d, d * min_other_deg);
            int x_hi = (d == 0) ? 0 : min(e, d + m - 1);
            for (int x = x_lo; x <= x_hi; ++x) {
                int keep = e - x;
                if (keep >= L_res && keep <= U_res) {
                    if (keep < min_keep) min_keep = keep;
                }
            }
            if (min_keep != numeric_limits<int>::max()) {
                res.push_back({d, min_keep});
            }
        }
        return res;
    }

    // Exact unpruned DP over k bins (rows or cols) summing to e
    bool dp_admissible(int k, int other_k, int e, const vector<pair<int, int>>& degs) const {
        if (degs.empty()) return false;
        int budget = (k - 1) * e - 2 * min_pairs_closed(other_k, e);
        if (budget < 0) return false;
        const int BIG = 1000000000;
        vector<int> dp(e + 1, BIG), ndp(e + 1, BIG);
        dp[0] = 0;
        for (int step = 0; step < k; ++step) {
            fill(ndp.begin(), ndp.end(), BIG);
            for (int s = 0; s <= e; ++s) {
                if (dp[s] >= BIG) continue;
                for (auto [d, cost] : degs) {
                    if (s + d <= e) {
                        int v = dp[s] + cost;
                        if (v < ndp[s + d]) ndp[s + d] = v;
                    }
                }
            }
            dp.swap(ndp);
        }
        return dp[e] <= budget;
    }

    bool can_exist(int m, int n, int a, int b, int e) const {
        if ((m - 1) * e < m * L[m - 1][n][a][b]) return false;
        if ((n - 1) * e < n * L[m][n - 1][a][b]) return false;

        int min_r = 0, min_c = 0;
        vector<pair<int, int>> r_degs, c_degs;
        while (true) {
            r_degs = feasible_degrees(m, n, a, b, e, min_c);
            c_degs = feasible_degrees(n, m, b, a, e, min_r);
            if (r_degs.empty() || c_degs.empty()) return false;
            int next_r = r_degs.front().first;
            int next_c = c_degs.front().first;
            if (next_r == min_r && next_c == min_c) break;
            min_r = next_r;
            min_c = next_c;
        }
        return dp_admissible(m, n, e, r_degs) && dp_admissible(n, m, e, c_degs);
    }

    struct CertStats {
        bool ok = true;
        string error;
        int lines = 0;
        long long checks = 0;
    };

    CertStats verify_cert(const string& path, int corrupt_line = -1, int delta = 0) {
        reset();
        CertStats st;
        ifstream in(path);
        if (!in) {
            st.ok = false;
            st.error = "cannot open " + path;
            return st;
        }
        string line;
        int lineno = 0;
        while (getline(in, line)) {
            lineno++;
            int m, n, a, b, claim;
            string extra;
            istringstream iss(line);
            if (!(iss >> m >> n >> a >> b >> claim) || (iss >> extra)) {
                st.ok = false;
                st.error = "syntax at line " + to_string(lineno);
                return st;
            }
            if (lineno == corrupt_line) claim += delta;
            if (m < a || n < b || m > MAXN || n > MAXN || a < 2 || a > MAXT ||
                b < 2 || b > MAXT || claim < 0 || claim > INF_CLAIM) {
                st.ok = false;
                st.error = "bounds at line " + to_string(lineno);
                return st;
            }
            int limit = min(claim - 1, U[m][n]);
            for (int e = 0; e <= limit; ++e) {
                edge_checks++;
                if (can_exist(m, n, a, b, e)) {
                    st.ok = false;
                    st.error = "FAILED line " + to_string(lineno) + " (" + to_string(m) + "," +
                               to_string(n) + "," + to_string(a) + "," + to_string(b) +
                               " >= " + to_string(claim) + ") at e=" + to_string(e);
                    st.lines = lineno;
                    st.checks = edge_checks;
                    return st;
                }
            }
            L[m][n][a][b] = max(L[m][n][a][b], claim);
            L[n][m][b][a] = max(L[n][m][b][a], claim);
        }
        st.lines = lineno;
        st.checks = edge_checks;
        return st;
    }
};

// Paired-quotient enumeration and GF(2) augmented-matrix Gaussian elimination.
// Augmented matrix has 120 equations (pairs of rows), 96 flag variables + 1 RHS column (bit 96).
using RowBits = bitset<97>;

static bool gf2_consistent_rhs(const array<uint16_t, 16>& rows, const array<uint8_t, 120>& rhs) {
    int var_id[16][16];
    int nvars = 0;
    for (int i = 0; i < 16; ++i) {
        for (int j = 0; j < 16; ++j) {
            if ((rows[i] >> j) & 1u) {
                var_id[i][j] = nvars++;
            } else {
                var_id[i][j] = -1;
            }
        }
    }
    if (nvars != 96) throw runtime_error("expected 96 flags");

    vector<RowBits> mat;
    mat.reserve(120);
    int eq_idx = 0;
    for (int a = 0; a < 16; ++a) {
        for (int b = a + 1; b < 16; ++b) {
            uint16_t inter = rows[a] & rows[b];
            if (popcount(inter) != 2) throw runtime_error("biplane intersection != 2");
            RowBits eq;
            for (int j = 0; j < 16; ++j) {
                if ((inter >> j) & 1u) {
                    eq.set(var_id[a][j]);
                    eq.set(var_id[b][j]);
                }
            }
            if (rhs[eq_idx] & 1u) eq.set(96);
            mat.push_back(eq);
            eq_idx++;
        }
    }

    int pivot_row = 0;
    for (int col = 0; col < 96 && pivot_row < (int)mat.size(); ++col) {
        int sel = -1;
        for (int r = pivot_row; r < (int)mat.size(); ++r) {
            if (mat[r][col]) {
                sel = r;
                break;
            }
        }
        if (sel == -1) continue;
        swap(mat[pivot_row], mat[sel]);
        for (int r = 0; r < (int)mat.size(); ++r) {
            if (r != pivot_row && mat[r][col]) {
                mat[r] ^= mat[pivot_row];
            }
        }
        pivot_row++;
    }
    for (int r = pivot_row; r < (int)mat.size(); ++r) {
        if (mat[r][96]) return false;
    }
    return true;
}

static bool gf2_consistent(const array<uint16_t, 16>& rows) {
    array<uint8_t, 120> ones;
    ones.fill(1);
    return gf2_consistent_rhs(rows, ones);
}

// Hussain-style invariant separating the three (16, 6, 2) biplanes up to isomorphism:
// counts (C_3 + C_3, C_6) decompositions across all 16 choices of distinguished column.
static pair<int, int> biplane_signature(const array<uint16_t, 16>& rows) {
    int total_c3c3 = 0;
    for (int col0 = 0; col0 < 16; ++col0) {
        vector<int> six;
        for (int r = 0; r < 16; ++r) {
            if ((rows[r] >> col0) & 1u) six.push_back(r);
        }
        pair<int, int> col_pair[16];
        for (int c = 0; c < 16; ++c) {
            if (c == col0) continue;
            int u = -1, v = -1;
            for (int k = 0; k < 6; ++k) {
                if ((rows[six[k]] >> c) & 1u) {
                    if (u < 0) u = k;
                    else v = k;
                }
            }
            col_pair[c] = {u, v};
        }
        for (int r = 0; r < 16; ++r) {
            if ((rows[r] >> col0) & 1u) continue;
            int adj[6][2];
            int deg[6]{};
            for (int c = 0; c < 16; ++c) {
                if (c != col0 && ((rows[r] >> c) & 1u)) {
                    auto [u, v] = col_pair[c];
                    adj[u][deg[u]++] = v;
                    adj[v][deg[v]++] = u;
                }
            }
            int prev = -1, cur = 0, len = 0;
            do {
                int nxt = (adj[cur][0] == prev) ? adj[cur][1] : adj[cur][0];
                prev = cur;
                cur = nxt;
                len++;
            } while (cur != 0);
            if (len == 3) total_c3c3++;
        }
    }
    return {total_c3c3, 160 - total_c3c3};
}

struct QuotientStats {
    int candidates = 0;
    int completions = 0;
    int signable = 0;
    bool synthetic_positive_ok = false;
    vector<pair<int, int>> sigs;
};

static void run_quotient_enumeration(QuotientStats& qs) {
    array<uint16_t, 16> rows{};
    for (int i = 0; i < 6; ++i) rows[i] = 1u;
    int col = 1;
    for (int i = 0; i < 6; ++i) {
        for (int j = i + 1; j < 6; ++j) {
            rows[i] |= uint16_t(1u << col);
            rows[j] |= uint16_t(1u << col);
            col++;
        }
    }
    vector<uint16_t> cands;
    for (uint32_t m = 0; m < (1u << 16); m += 2) {
        if (popcount(m) != 6) continue;
        bool ok = true;
        for (int i = 0; i < 6; ++i) {
            if (popcount(uint32_t(m & rows[i])) != 2) {
                ok = false;
                break;
            }
        }
        if (ok) cands.push_back((uint16_t)m);
    }
    qs.candidates = (int)cands.size();

    auto dfs = [&](auto&& self, int idx, const vector<uint16_t>& pool) -> void {
        if (idx == 16) {
            qs.completions++;
            for (int c = 0; c < 16; ++c) {
                int deg = 0;
                for (int r = 0; r < 16; ++r) deg += (rows[r] >> c) & 1u;
                if (deg != 6) throw runtime_error("column degree != 6 in completion");
            }
            if (gf2_consistent(rows)) qs.signable++;
            if (qs.completions == 1) {
                // Positive synthetic control: assign an explicit nontrivial flag vector x in GF(2)^96,
                // compute its exact parity image b = A x, and confirm the GF(2) solver accepts (A, b).
                int var_id[16][16];
                int nvars = 0;
                for (int i = 0; i < 16; ++i) {
                    for (int j = 0; j < 16; ++j) {
                        var_id[i][j] = ((rows[i] >> j) & 1u) ? nvars++ : -1;
                    }
                }
                array<uint8_t, 96> synth_x{};
                for (int v = 0; v < 96; ++v) synth_x[v] = uint8_t((v * 7 + 3) & 1);
                array<uint8_t, 120> synth_rhs{};
                int eq_idx = 0;
                for (int a = 0; a < 16; ++a) {
                    for (int b = a + 1; b < 16; ++b) {
                        uint16_t inter = rows[a] & rows[b];
                        uint8_t sum = 0;
                        for (int j = 0; j < 16; ++j) {
                            if ((inter >> j) & 1u) {
                                sum ^= synth_x[var_id[a][j]];
                                sum ^= synth_x[var_id[b][j]];
                            }
                        }
                        synth_rhs[eq_idx++] = sum;
                    }
                }
                qs.synthetic_positive_ok = gf2_consistent_rhs(rows, synth_rhs);
            }
            qs.sigs.push_back(biplane_signature(rows));
            return;
        }
        int need = 16 - idx;
        for (int i = 0; i + need <= (int)pool.size(); ++i) {
            rows[idx] = pool[i];
            vector<uint16_t> nxt;
            for (int j = i + 1; j < (int)pool.size(); ++j) {
                if (popcount(uint32_t(pool[i] & pool[j])) == 2) nxt.push_back(pool[j]);
            }
            if ((int)nxt.size() >= need - 1) self(self, idx + 1, nxt);
        }
    };
    dfs(dfs, 6, cands);
}

int main(int argc, char** argv) {
    string base = (argc >= 2) ? string(argv[1]) : "certificates";
    if (!base.empty() && base.back() != '/') base.push_back('/');

    CleanChecker chk;

    cout << "=== 1. VERIFICATION OF core.txt (BR(2,8) <= 32) ===\n";
    auto st_core = chk.verify_cert(base + "core.txt");
    cout << "core.txt: ok=" << st_core.ok << " lines=" << st_core.lines
         << " edge_checks=" << st_core.checks;
    if (!st_core.ok) cout << " ERROR=" << st_core.error;
    cout << "\n";
    if (!st_core.ok) return 1;

    cout << "  L(26,15,4,8) = " << chk.L[26][15][4][8]
         << " (and transpose L(15,26,8,4) = " << chk.L[15][26][8][4] << ")\n";
    cout << "  U(27,15) = " << chk.U[27][15] << "; 26*U(27,15) = " << 26 * chk.U[27][15]
         << " vs 27*86 = " << 27 * 86 << " => (27,15,4,8) IMPOSSIBLE\n";
    cout << "  U(29,18) = " << chk.U[29][18] << " < 29*4=" << 29 * 4
         << "; U(30,22) = " << chk.U[30][22] << " < 30*5=" << 30 * 5
         << "; U(31,27) = " << chk.U[31][27] << " < 31*6=" << 31 * 6
         << " => (31,27,7,8) IMPOSSIBLE\n";
    if (chk.L[26][15][4][8] < 86 || 26 * chk.U[27][15] >= 27 * 86 ||
        chk.U[29][18] >= 29 * 4 || chk.U[30][22] >= 30 * 5 || chk.U[31][27] >= 31 * 6) {
        cerr << "Degree-descent check failed\n";
        return 2;
    }

    cout << "\n=== 2. VERIFICATION OF PAIRED-QUOTIENT (16,6,2) BIPLANES ===\n";
    QuotientStats qs;
    run_quotient_enumeration(qs);
    cout << "candidates=" << qs.candidates << " completions=" << qs.completions
         << " signable=" << qs.signable
         << " positive_synthetic_control=" << (qs.synthetic_positive_ok ? "PASS" : "FAIL") << "\n";
    sort(qs.sigs.begin(), qs.sigs.end());
    cout << "Biplane signature histogram (total C3+C3, total C6 across 16 distinguished cols):\n";
    for (size_t i = 0; i < qs.sigs.size(); ) {
        size_t j = i;
        while (j < qs.sigs.size() && qs.sigs[j] == qs.sigs[i]) j++;
        cout << "  (" << qs.sigs[i].first << ", " << qs.sigs[i].second << "): " << (j - i) << " completions\n";
        i = j;
    }
    if (qs.signable != 0 || !qs.synthetic_positive_ok) return 3;

    cout << "\n=== 3. VERIFICATION OF proof.txt (ALL BR(2,5..10)) ===\n";
    auto st_full = chk.verify_cert(base + "proof.txt");
    cout << "proof.txt: ok=" << st_full.ok << " lines=" << st_full.lines
         << " edge_checks=" << st_full.checks;
    if (!st_full.ok) cout << " ERROR=" << st_full.error;
    cout << "\n";
    if (!st_full.ok) return 4;

    array<pair<int, int>, 6> targets = {{{5, 17}, {6, 22}, {7, 26}, {8, 32}, {9, 38}, {10, 44}}};
    for (auto [t, N] : targets) {
        int lv = chk.L[N][N][t][t];
        int uv = chk.U[N][N];
        cout << "  BR(2," << t << ") at N=" << N << ": L=" << lv << " U=" << uv;
        if (t == 8) {
            cout << " (L(31,27,7,8)=" << chk.L[31][27][7][8] << ", U(31,27)=" << chk.U[31][27]
                 << ", plus 0 signable biplanes => BR(2,8) <= 32 PASS)\n";
            if (chk.L[31][27][7][8] <= chk.U[31][27]) return 5;
        } else {
            cout << (lv > uv ? " => PASS BR(2," + to_string(t) + ") <= " + to_string(N) : " => FAIL") << "\n";
            if (lv <= uv) return 5;
        }
    }

    cout << "\n=== 4. NEGATIVE CONTROLS ON CERTIFICATES ===\n";
    auto bad1 = chk.verify_cert(base + "core.txt", 200, +1);
    cout << "Negative Control A (core.txt line 200: 86->87): "
         << (!bad1.ok ? "REJECTED AS EXPECTED (" + bad1.error + ")" : "BUG: ACCEPTED!") << "\n";
    if (bad1.ok) return 6;

    auto bad2 = chk.verify_cert(base + "core.txt", 100, +1);
    cout << "Negative Control B (core.txt line 100: +1): "
         << (!bad2.ok ? "REJECTED AS EXPECTED (" + bad2.error + ")" : "BUG: ACCEPTED!") << "\n";
    if (bad2.ok) return 7;

    auto bad3 = chk.verify_cert(base + "core.txt", 1, +1);
    cout << "Negative Control C (core.txt line 1: +1): "
         << (!bad3.ok ? "REJECTED AS EXPECTED (" + bad3.error + ")" : "BUG: ACCEPTED!") << "\n";
    if (bad3.ok) return 8;

    cout << "ALL UPPER-BOUND VERIFICATIONS AND NEGATIVE CONTROLS PASSED.\n";
    return 0;
}
