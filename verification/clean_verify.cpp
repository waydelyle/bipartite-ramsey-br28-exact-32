#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

struct Matrix {
    int n = 0;
    vector<uint64_t> row_red;   // bit c is 1 if (r, c) is red
    vector<uint64_t> col_red;   // bit r is 1 if (r, c) is red
    vector<uint64_t> col_blue;  // bit r is 1 if (r, c) is blue
    int red_edges = 0;
};

Matrix load_matrix(const string& path, int expected_n) {
    ifstream in(path);
    if (!in) throw runtime_error("cannot open " + path);
    vector<string> lines;
    string line;
    while (getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        lines.push_back(line);
    }
    if ((int)lines.size() != expected_n) {
        throw runtime_error("row count mismatch: got " + to_string(lines.size()) +
                            " expected " + to_string(expected_n));
    }
    Matrix M;
    M.n = expected_n;
    M.row_red.assign(expected_n, 0);
    M.col_red.assign(expected_n, 0);
    M.col_blue.assign(expected_n, 0);
    uint64_t full = (expected_n == 64) ? ~uint64_t(0) : ((uint64_t(1) << expected_n) - 1);
    for (int r = 0; r < expected_n; ++r) {
        if ((int)lines[r].size() != expected_n) {
            throw runtime_error("col count mismatch at row " + to_string(r));
        }
        for (int c = 0; c < expected_n; ++c) {
            char ch = lines[r][c];
            if (ch != '0' && ch != '1') {
                throw runtime_error("non-binary char at (" + to_string(r) + "," + to_string(c) + ")");
            }
            if (ch == '1') {
                M.row_red[r] |= (uint64_t(1) << c);
                M.col_red[c] |= (uint64_t(1) << r);
                M.red_edges++;
            }
        }
    }
    for (int c = 0; c < expected_n; ++c) {
        M.col_blue[c] = full ^ M.col_red[c];
    }
    return M;
}

struct CheckResult {
    bool ok = true;
    string reason;
    int max_red_row_pair = 0;
    int max_red_col_pair = 0;
    uint64_t blue_subsets_checked = 0;
    int max_blue_common = 0;
    array<uint64_t, 65> blue_hist{};
};

static uint64_t binom_u64(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    __int128 res = 1;
    for (int i = 1; i <= k; ++i) res = res * (n - k + i) / i;
    return (uint64_t)res;
}

// Recursive DFS over all C(n, t) column subsets
void dfs_blue(const Matrix& M, int t, int start_col, int picked, uint64_t common_rows,
              vector<int>& cur_cols, CheckResult& res) {
    if (!res.ok) return;
    if (picked == t) {
        res.blue_subsets_checked++;
        int cnt = popcount(common_rows);
        res.blue_hist[cnt]++;
        if (cnt > res.max_blue_common) res.max_blue_common = cnt;
        if (cnt >= t) {
            res.ok = false;
            res.reason = "FOUND BLUE K(" + to_string(t) + "," + to_string(t) + ") cols:";
            for (int c : cur_cols) res.reason += " " + to_string(c);
            res.reason += " rows:";
            uint64_t tmp = common_rows;
            for (int i = 0; i < t; ++i) {
                int r = countr_zero(tmp);
                tmp &= tmp - 1;
                res.reason += " " + to_string(r);
            }
        }
        return;
    }
    int need = t - picked;
    int limit = M.n - need;
    for (int c = start_col; c <= limit; ++c) {
        cur_cols[picked] = c;
        dfs_blue(M, t, c + 1, picked + 1, common_rows & M.col_blue[c], cur_cols, res);
        if (!res.ok) return;
    }
}

CheckResult verify_witness(const Matrix& M, int t) {
    CheckResult res;
    // 1. Check all row pairs for red K_{2,2}
    for (int r1 = 0; r1 < M.n; ++r1) {
        for (int r2 = r1 + 1; r2 < M.n; ++r2) {
            uint64_t inter = M.row_red[r1] & M.row_red[r2];
            int cnt = popcount(inter);
            if (cnt > res.max_red_row_pair) res.max_red_row_pair = cnt;
            if (cnt >= 2) {
                res.ok = false;
                int c1 = countr_zero(inter);
                int c2 = countr_zero(inter & (inter - 1));
                res.reason = "FOUND RED K(2,2) rows " + to_string(r1) + "," + to_string(r2) +
                             " cols " + to_string(c1) + "," + to_string(c2);
                return res;
            }
        }
    }
    // 2. Independently check all column pairs for red K_{2,2}
    for (int c1 = 0; c1 < M.n; ++c1) {
        for (int c2 = c1 + 1; c2 < M.n; ++c2) {
            int cnt = popcount(M.col_red[c1] & M.col_red[c2]);
            if (cnt > res.max_red_col_pair) res.max_red_col_pair = cnt;
            if (cnt >= 2) {
                res.ok = false;
                res.reason = "FOUND RED K(2,2) via col pair " + to_string(c1) + "," + to_string(c2);
                return res;
            }
        }
    }
    // 3. Exhaustively check all C(n, t) column subsets for blue K_{t,t}
    uint64_t full = (M.n == 64) ? ~uint64_t(0) : ((uint64_t(1) << M.n) - 1);
    vector<int> cur_cols(t);
    dfs_blue(M, t, 0, 0, full, cur_cols, res);
    if (res.ok) {
        uint64_t expected = binom_u64(M.n, t);
        if (res.blue_subsets_checked != expected) {
            throw runtime_error("subset count mismatch");
        }
    }
    return res;
}

void flip_edge(Matrix& M, int r, int c) {
    uint64_t rb = uint64_t(1) << c;
    uint64_t cb = uint64_t(1) << r;
    bool was_red = (M.row_red[r] & rb) != 0;
    M.row_red[r] ^= rb;
    M.col_red[c] ^= cb;
    M.col_blue[c] ^= cb;
    M.red_edges += was_red ? -1 : 1;
}

int main(int argc, char** argv) {
    string base = (argc >= 2) ? string(argv[1]) : "witnesses";
    if (!base.empty() && base.back() != '/') base.push_back('/');

    struct Case { string file; int n; int t; };
    vector<Case> cases = {
        {"w5_16.txt", 16, 5},
        {"w6_17.txt", 17, 6},
        {"w7_24.txt", 24, 7},
        {"w8_26.txt", 26, 8},
        {"w8_31.txt", 31, 8},
        {"w9_33.txt", 33, 9},
        {"w10_35.txt", 35, 10},
        {"w10_36.txt", 36, 10},
        {"prior6.txt", 17, 6},
        {"prior7.txt", 24, 7},
        {"prior8.txt", 26, 8},
    };

    cout << "=== EXHAUSTIVE WITNESS VERIFICATION ===\n";
    for (const auto& tc : cases) {
        Matrix M = load_matrix(base + tc.file, tc.n);
        CheckResult res = verify_witness(M, tc.t);
        cout << tc.file << " (" << tc.n << "x" << tc.n << ", t=" << tc.t << ")"
             << " red_edges=" << M.red_edges
             << " max_red_inter=(" << res.max_red_row_pair << "," << res.max_red_col_pair << ")"
             << " blue_subsets=" << res.blue_subsets_checked
             << " max_blue_common=" << res.max_blue_common
             << " => " << (res.ok ? ("PASS BR(2," + to_string(tc.t) + ") >= " + to_string(tc.n + 1))
                                  : ("FAIL: " + res.reason))
             << "\n";
        if (!res.ok) return 1;
        if (tc.file == "w8_31.txt") {
            cout << "  w8_31 histogram: ";
            for (int i = 0; i <= res.max_blue_common; ++i) cout << res.blue_hist[i] << " ";
            cout << "\n";
            array<bool, 31> diff{};
            for (int d : {0, 1, 3, 8, 12, 18}) diff[d] = true;
            bool exact_pg = true;
            for (int r = 0; r < 31; ++r) {
                for (int c = 0; c < 31; ++c) {
                    if (bool((M.row_red[r] >> c) & 1) != diff[(c - r + 31) % 31]) exact_pg = false;
                }
            }
            cout << "  w8_31 matches PG(2,5) diff set {0,1,3,8,12,18} mod 31: "
                 << (exact_pg ? "YES" : "NO") << "\n";
        }
    }

    cout << "\n=== NEGATIVE CONTROLS ===\n";
    // Control 1: Flip 1 blue edge to red in w8_31.txt -> must create red K_{2,2}
    {
        Matrix M = load_matrix(base + "w8_31.txt", 31);
        int fr = -1, fc = -1;
        for (int r = 0; r < 31 && fr < 0; ++r) {
            for (int c = 0; c < 31 && fr < 0; ++c) {
                if (((M.row_red[r] >> c) & 1) == 0) { fr = r; fc = c; }
            }
        }
        flip_edge(M, fr, fc);
        CheckResult res = verify_witness(M, 8);
        cout << "Control 1 (w8_31 0->1 at " << fr << "," << fc << "): "
             << (!res.ok ? "REJECTED AS EXPECTED (" + res.reason + ")" : "BUG: ACCEPTED!") << "\n";
        if (res.ok) return 2;
    }

    // Control 2: Flip 1 red edge to blue in w8_31.txt to create blue K_{8,8}
    {
        Matrix M = load_matrix(base + "w8_31.txt", 31);
        int fr = -1, fc = -1;
        uint64_t full = (uint64_t(1) << 31) - 1;
        vector<int> cols(8);
        bool found = false;
        auto find_near = [&](auto&& self, int start, int picked, uint64_t mask) -> void {
            if (found) return;
            if (picked == 8) {
                if (popcount(mask) == 7) {
                    for (int r = 0; r < 31; ++r) {
                        if ((mask >> r) & 1) continue;
                        int red_cnt = 0, last_c = -1;
                        for (int c : cols) {
                            if ((M.row_red[r] >> c) & 1) { red_cnt++; last_c = c; }
                        }
                        if (red_cnt == 1) {
                            fr = r; fc = last_c; found = true; return;
                        }
                    }
                }
                return;
            }
            if (popcount(mask) < 7) return;
            for (int c = start; c <= 31 - (8 - picked); ++c) {
                cols[picked] = c;
                self(self, c + 1, picked + 1, mask & M.col_blue[c]);
                if (found) return;
            }
        };
        find_near(find_near, 0, 0, full);
        if (!found) {
            cout << "Could not find 1-flip blue K_{8,8} candidate in w8_31\n";
            return 3;
        }
        flip_edge(M, fr, fc);
        CheckResult res = verify_witness(M, 8);
        cout << "Control 2 (w8_31 1->0 at " << fr << "," << fc << "): "
             << (!res.ok ? "REJECTED AS EXPECTED (" + res.reason + ")" : "BUG: ACCEPTED!") << "\n";
        if (res.ok) return 4;
    }

    // Control 3: Flip 1 blue edge to red in w10_36.txt -> must create red K_{2,2}
    {
        Matrix M = load_matrix(base + "w10_36.txt", 36);
        int fr = -1, fc = -1;
        for (int r1 = 0; r1 < 36 && fr < 0; ++r1) {
            for (int r2 = r1 + 1; r2 < 36 && fr < 0; ++r2) {
                if (popcount(M.row_red[r1] & M.row_red[r2]) == 1) {
                    uint64_t diff = M.row_red[r1] & ~M.row_red[r2];
                    if (diff) { fr = r2; fc = countr_zero(diff); }
                }
            }
        }
        flip_edge(M, fr, fc);
        CheckResult res = verify_witness(M, 10);
        cout << "Control 3 (w10_36 0->1 at " << fr << "," << fc << "): "
             << (!res.ok ? "REJECTED AS EXPECTED (" + res.reason + ")" : "BUG: ACCEPTED!") << "\n";
        if (res.ok) return 5;
    }

    // Control 4: Flip 1 red edge to blue in w5_16.txt -> must create blue K_{5,5}
    {
        Matrix M = load_matrix(base + "w5_16.txt", 16);
        int fr = -1, fc = -1;
        for (int r = 0; r < 16 && fr < 0; ++r) {
            for (int c = 0; c < 16 && fr < 0; ++c) {
                if ((M.row_red[r] >> c) & 1) { fr = r; fc = c; }
            }
        }
        flip_edge(M, fr, fc);
        CheckResult res = verify_witness(M, 5);
        cout << "Control 4 (w5_16 1->0 at " << fr << "," << fc << "): "
             << (!res.ok ? "REJECTED AS EXPECTED (" + res.reason + ")" : "BUG: ACCEPTED!") << "\n";
        if (res.ok) return 6;
    }

    cout << "ALL WITNESS VERIFICATIONS AND NEGATIVE CONTROLS PASSED.\n";
    return 0;
}
