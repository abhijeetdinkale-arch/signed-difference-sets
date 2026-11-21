// Exact quotient-lifting exhaustive solver for cyclic SDS(v, k, lam, [v])
// with self-tests on known controls and exact settlement of v = 39.
// Compile: clang++ -O3 -std=c++17 src/exhaust_v39.cpp -o src/exhaust_v39

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

struct Triple {
    int8_t a[3];
    int8_t sum;
    int8_t k_cnt;
    int8_t n_cnt;
};

struct ExhaustResult {
    std::string name;
    int v, k, lam, q, h;
    std::string status; // "No", "Yes", "Timeout"
    long long canonical_quotients = 0;
    long long total_nodes = 0;
    long long full_candidates_checked = 0;
    double elapsed_sec = 0.0;
    std::vector<int> witness_P;
    std::vector<int> witness_N;
    std::string note;
};

static bool check_full_cyclic(int v, int k, int lam, const int8_t* a) {
    int nz = 0;
    for (int i = 0; i < v; ++i) nz += (a[i] != 0);
    if (nz != k) return false;
    for (int d = 1; d <= v / 2; ++d) {
        int sum = 0;
        for (int i = 0; i < v; ++i) {
            int j = i + d;
            if (j >= v) j -= v;
            sum += a[i] * a[j];
        }
        if (sum != lam) return false;
    }
    return true;
}

static bool is_lex_min_shift(const std::vector<int>& A) {
    int q = (int)A.size();
    for (int s = 1; s < q; ++s) {
        for (int i = 0; i < q; ++i) {
            int x = A[i];
            int y = A[(i + s) % q];
            if (x < y) break;
            if (x > y) return false;
        }
    }
    return true;
}

// Enumerate all canonical (lex-min under cyclic shift) quotient vectors A[0..q-1] in [-h..h]
// for Q = Z_q (h = v / q), satisfying:
//   sum A_j = s_val (taking s_val >= 0 WLOG since -D is an SDS iff D is),
//   sum A_j^2 = n + lam*h,
//   sum_j A_j A_{j+y} = lam*h for all y = 1..q/2,
//   sum |A_j| <= k <= sum (h - ((h - A_j) & 1)).
static std::vector<std::vector<int>> enumerate_quotients(int q, int h, int k, int lam, int n, int s_val) {
    const int target_sq = n + lam * h;
    const int target_corr = lam * h;

    // Meet-in-the-middle for q <= 15
    int m1 = q / 2;
    int m2 = q - m1;
    std::map<std::pair<int, int>, std::vector<std::vector<int>>> left;

    std::vector<int> cur;
    auto gen1 = [&](auto& self, int idx, int sm, int sq) -> void {
        if (idx == m1) {
            left[{sm, sq}].push_back(cur);
            return;
        }
        for (int val = -h; val <= h; ++val) {
            cur.push_back(val);
            self(self, idx + 1, sm + val, sq + val * val);
            cur.pop_back();
        }
    };
    gen1(gen1, 0, 0, 0);

    std::vector<std::vector<int>> out;
    std::vector<int> full(q);
    auto gen2 = [&](auto& self, int idx, int sm, int sq) -> void {
        if (idx == m2) {
            auto it = left.find({s_val - sm, target_sq - sq});
            if (it == left.end()) return;
            for (const auto& L : it->second) {
                for (int i = 0; i < m1; ++i) full[i] = L[i];
                for (int i = 0; i < m2; ++i) full[m1 + i] = cur[i];
                int mn_k = 0, mx_k = 0;
                for (int x : full) {
                    mn_k += std::abs(x);
                    mx_k += h - ((h - x) & 1);
                }
                if (mn_k > k || k > mx_k) continue;
                bool ok = true;
                for (int y = 1; y <= q / 2; ++y) {
                    int c = 0;
                    for (int i = 0; i < q; ++i) {
                        int j = i + y;
                        if (j >= q) j -= q;
                        c += full[i] * full[j];
                    }
                    if (c != target_corr) { ok = false; break; }
                }
                if (ok && is_lex_min_shift(full)) {
                    out.push_back(full);
                }
            }
            return;
        }
        for (int val = -h; val <= h; ++val) {
            // Simple bound: max remaining sq <= (m2 - idx - 1) * h * h
            int rem = m2 - idx - 1;
            int nsq = sq + val * val;
            if (nsq > target_sq) continue;
            // Also min sum check not needed since 7^7 small for q=13, m2=7 (or q=5,7)
            cur.push_back(val);
            self(self, idx + 1, sm + val, nsq);
            cur.pop_back();
        }
    };
    gen2(gen2, 0, 0, 0);
    return out;
}

// Exhaustively solve cyclic SDS(v, k, lam, [v]) via Q = Z_q with coset size h = 3 (v = 3*q).
// Uses exact Z_3 quotient feasibility (B0, B1, B2), |N| budget, and full cyclic verification.
static ExhaustResult solve_h3_cyclic(const std::string& name, int v, int k, int lam, double time_limit_sec) {
    auto t0 = std::chrono::steady_clock::now();
    ExhaustResult res;
    res.name = name;
    res.v = v;
    res.k = k;
    res.lam = lam;
    res.q = v / 3;
    res.h = 3;
    const int q = res.q;
    const int h = 3;
    const int n = k - lam;
    const int s_val = (int)std::llround(std::sqrt((double)lam * (v - 1) + k));
    const int target_N = (k - s_val) / 2;

    // 1. Precompute valid Z_3 quotient sums (B0, B1, B2)
    // B0 + B1 + B2 = s_val, B0^2 + B1^2 + B2^2 = n + q * lam, |Bi| <= q
    std::vector<std::array<int, 3>> valid_B;
    int target_Bsq = n + q * lam;
    for (int b0 = -q; b0 <= q; ++b0) {
        for (int b1 = -q; b1 <= q; ++b1) {
            int b2 = s_val - b0 - b1;
            if (std::abs(b2) > q) continue;
            if (b0 * b0 + b1 * b1 + b2 * b2 == target_Bsq) {
                valid_B.push_back({b0, b1, b2});
            }
        }
    }
    if (valid_B.empty()) {
        res.status = "No";
        res.note = "Z_3 quotient empty";
        res.elapsed_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return res;
    }

    // 2. Enumerate canonical Z_q quotient vectors A[0..q-1]
    auto quotients = enumerate_quotients(q, h, k, lam, n, s_val);
    res.canonical_quotients = (long long)quotients.size();
    if (quotients.empty()) {
        res.status = "No";
        res.note = "Z_q quotient empty";
        res.elapsed_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        return res;
    }

    // 3. Precompute all 27 triples in {-1, 0, 1}^3 grouped by sum A in [-3..3]
    std::vector<Triple> by_sum[7]; // index A + 3
    for (int x0 : {-1, 0, 1}) {
        for (int x1 : {-1, 0, 1}) {
            for (int x2 : {-1, 0, 1}) {
                int sm = x0 + x1 + x2;
                int kc = std::abs(x0) + std::abs(x1) + std::abs(x2);
                int nc = (x0 == -1) + (x1 == -1) + (x2 == -1);
                by_sum[sm + 3].push_back({{(int8_t)x0, (int8_t)x1, (int8_t)x2}, (int8_t)sm, (int8_t)kc, (int8_t)nc});
            }
        }
    }

    std::vector<int8_t> a(v, 0);
    bool found_yes = false;
    bool timed_out = false;
    std::vector<int8_t> best_a;

    for (const auto& A : quotients) {
        if (found_yes || timed_out) break;

        // Order cosets j = 0..q-1 by fewest compatible triples (respecting |N| <= target_N)
        std::vector<std::vector<Triple>> cands(q);
        bool impossible_q = false;
        int min_n_sum = 0, max_n_sum = 0;
        for (int j = 0; j < q; ++j) {
            for (const auto& tr : by_sum[A[j] + 3]) {
                if (tr.n_cnt <= target_N) {
                    cands[j].push_back(tr);
                }
            }
            if (cands[j].empty()) { impossible_q = true; break; }
            int mn = 9, mx = -1;
            for (const auto& tr : cands[j]) {
                mn = std::min(mn, (int)tr.n_cnt);
                mx = std::max(mx, (int)tr.n_cnt);
            }
            min_n_sum += mn;
            max_n_sum += mx;
        }
        if (impossible_q || target_N < min_n_sum || target_N > max_n_sum) continue;

        // Sort order: smallest branching first, breaking ties to keep j and j+q... wait: smallest branching first!
        std::vector<int> order(q);
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](int i, int j) {
            return cands[i].size() < cands[j].size();
        });

        // Precompute suffix min/max for n_cnt and B0, B1, B2!
        std::vector<int> suf_min_n(q + 1, 0), suf_max_n(q + 1, 0);
        std::vector<std::array<int, 3>> suf_min_B(q + 1, {0, 0, 0}), suf_max_B(q + 1, {0, 0, 0});
        for (int idx = q - 1; idx >= 0; --idx) {
            int j = order[idx];
            int mnn = 9, mxn = -1;
            std::array<int, 3> mnB = {9, 9, 9}, mxB = {-9, -9, -9};
            for (const auto& tr : cands[j]) {
                mnn = std::min(mnn, (int)tr.n_cnt);
                mxn = std::max(mxn, (int)tr.n_cnt);
                for (int t = 0; t < 3; ++t) {
                    int elem = j + t * q;
                    int r3 = elem % 3;
                    mnB[r3] = std::min(mnB[r3], (int)tr.a[t]);
                    mxB[r3] = std::max(mxB[r3], (int)tr.a[t]);
                }
            }
            suf_min_n[idx] = suf_min_n[idx + 1] + mnn;
            suf_max_n[idx] = suf_max_n[idx + 1] + mxn;
            for (int r3 = 0; r3 < 3; ++r3) {
                suf_min_B[idx][r3] = suf_min_B[idx + 1][r3] + mnB[r3];
                suf_max_B[idx][r3] = suf_max_B[idx + 1][r3] + mxB[r3];
            }
        }

        // Map for each j and t=0..2 which r3 = (j + t*q) % 3 it contributes to
        // Note: requires gcd(q, 3) == 1 so each coset hits all 3 residues mod 3 once.
        if (q % 3 == 0) {
            res.status = "Error";
            res.note = "solve_h3_cyclic requires gcd(q, 3) == 1";
            return res;
        }
        std::vector<std::array<int, 3>> r3_map(q);
        for (int j = 0; j < q; ++j) {
            for (int t = 0; t < 3; ++t) r3_map[j][t] = (j + t * q) % 3;
        }

        // Backtrack (pass curB by value so backtracking never corrupts sibling branches)
        auto dfs = [&](auto& self, int depth, int curN, std::array<int, 3> curB) -> void {
            if (found_yes || timed_out) return;
            ++res.total_nodes;
            if ((res.total_nodes & 0xFFFFF) == 0) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (el > time_limit_sec) { timed_out = true; return; }
            }
            if (depth == q) {
                if (curN != target_N) return;
                // Check Z_3 quotient match
                bool okB = false;
                for (const auto& vb : valid_B) {
                    if (curB == vb) { okB = true; break; }
                }
                if (!okB) return;
                ++res.full_candidates_checked;
                if (check_full_cyclic(v, k, lam, a.data())) {
                    found_yes = true;
                    best_a = a;
                }
                return;
            }
            int j = order[depth];
            const auto& rm = r3_map[j];
            for (const auto& tr : cands[j]) {
                int nn = curN + tr.n_cnt;
                if (nn + suf_min_n[depth + 1] > target_N || nn + suf_max_n[depth + 1] < target_N) continue;
                std::array<int, 3> nB = curB;
                nB[rm[0]] += tr.a[0];
                nB[rm[1]] += tr.a[1];
                nB[rm[2]] += tr.a[2];
                // Check if at least one valid_B lies in [nB + suf_min_B, nB + suf_max_B]
                bool b_ok = false;
                for (const auto& vb : valid_B) {
                    if (vb[0] >= nB[0] + suf_min_B[depth + 1][0] && vb[0] <= nB[0] + suf_max_B[depth + 1][0] &&
                        vb[1] >= nB[1] + suf_min_B[depth + 1][1] && vb[1] <= nB[1] + suf_max_B[depth + 1][1] &&
                        vb[2] >= nB[2] + suf_min_B[depth + 1][2] && vb[2] <= nB[2] + suf_max_B[depth + 1][2]) {
                        b_ok = true;
                        break;
                    }
                }
                if (!b_ok) continue;

                a[j] = tr.a[0];
                a[j + q] = tr.a[1];
                a[j + 2 * q] = tr.a[2];
                self(self, depth + 1, nn, nB);
                if (found_yes || timed_out) return;
            }
        };
        dfs(dfs, 0, 0, {0, 0, 0});
    }

    res.elapsed_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (found_yes) {
        res.status = "Yes";
        for (int i = 0; i < v; ++i) {
            if (best_a[i] == 1) res.witness_P.push_back(i);
            else if (best_a[i] == -1) res.witness_N.push_back(i);
        }
    } else if (timed_out) {
        res.status = "Timeout";
    } else {
        res.status = "No";
        res.note = "Exhaustive search over all canonical Z_" + std::to_string(q) + " quotients & lifts";
    }
    return res;
}

int main() {
    std::vector<ExhaustResult> results;
    // Known ground-truth controls (both v divisible by 3 -> h=3 solver applies directly!):
    results.push_back(solve_h3_cyclic("SDS(15,7,3,[15])", 15, 7, 3, 10.0));   // Known Yes (Paley/Singer)
    results.push_back(solve_h3_cyclic("SDS(15,8,2,[15])", 15, 8, 2, 10.0));   // Known No
    results.push_back(solve_h3_cyclic("SDS(21,5,1,[21])", 21, 5, 1, 10.0));   // Known Yes (Singer)

    // Open v = 39 targets!
    results.push_back(solve_h3_cyclic("SDS(39,20,8,[39])", 39, 20, 8, 15.0));
    results.push_back(solve_h3_cyclic("SDS(39,17,4,[39])", 39, 17, 4, 15.0));
    results.push_back(solve_h3_cyclic("SDS(39,30,3,[39])", 39, 30, 3, 15.0));

    std::ofstream fout("results/exact_exhaust.json");
    fout << "[\n";
    for (size_t idx = 0; idx < results.size(); ++idx) {
        const auto& r = results[idx];
        std::cout << r.name << " -> " << r.status
                  << " | quots=" << r.canonical_quotients
                  << " | nodes=" << r.total_nodes
                  << " | full_checked=" << r.full_candidates_checked
                  << " | time=" << r.elapsed_sec << "s\n";
        fout << "  {\n"
             << "    \"name\": \"" << r.name << "\",\n"
             << "    \"v\": " << r.v << ", \"k\": " << r.k << ", \"lambda\": " << r.lam << ",\n"
             << "    \"quotient_q\": " << r.q << ", \"coset_h\": " << r.h << ",\n"
             << "    \"status\": \"" << r.status << "\",\n"
             << "    \"canonical_quotients\": " << r.canonical_quotients << ",\n"
             << "    \"total_nodes\": " << r.total_nodes << ",\n"
             << "    \"full_candidates_checked\": " << r.full_candidates_checked << ",\n"
             << "    \"elapsed_sec\": " << r.elapsed_sec << ",\n"
             << "    \"note\": \"" << r.note << "\"";
        if (!r.witness_P.empty() || !r.witness_N.empty()) {
            fout << ",\n    \"P\": [";
            for (size_t i = 0; i < r.witness_P.size(); ++i) fout << (i ? "," : "") << r.witness_P[i];
            fout << "],\n    \"N\": [";
            for (size_t i = 0; i < r.witness_N.size(); ++i) fout << (i ? "," : "") << r.witness_N[i];
            fout << "]";
        }
        fout << "\n  }" << (idx + 1 < results.size() ? "," : "") << "\n";
    }
    fout << "]\n";
    return 0;
}
