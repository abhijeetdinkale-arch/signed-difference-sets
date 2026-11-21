// Fast parallel C++17 incremental swap Simulated Annealing / Tabu search
// for Open Signed Difference Sets in finite abelian groups.
// Compile: clang++ -O3 -std=c++17 -pthread src/sds_search.cpp -o src/sds_search

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

struct Group {
    int v;
    std::vector<int> factors;
    std::vector<std::vector<int>> elems;
    std::vector<uint8_t> sub; // sub[a * v + b] = a - b in G

    void init(const std::vector<int>& G) {
        factors = G;
        v = 1;
        for (int g : G) v *= g;
        int d = (int)G.size();
        elems.assign(v, std::vector<int>(d, 0));
        for (int idx = 0; idx < v; ++idx) {
            int tmp = idx;
            for (int i = d - 1; i >= 0; --i) {
                elems[idx][i] = tmp % G[i];
                tmp /= G[i];
            }
        }
        // Build index map
        auto encode = [&](const std::vector<int>& vec) {
            int idx = 0;
            for (int i = 0; i < d; ++i) {
                idx = idx * G[i] + vec[i];
            }
            return idx;
        };
        sub.assign(v * v, 0);
        std::vector<int> diff(d);
        for (int a = 0; a < v; ++a) {
            for (int b = 0; b < v; ++b) {
                for (int i = 0; i < d; ++i) {
                    int x = elems[a][i] - elems[b][i];
                    if (x < 0) x += G[i];
                    diff[i] = x;
                }
                sub[a * v + b] = (uint8_t)encode(diff);
            }
        }
    }
};

struct Task {
    std::string name;
    int v, k, lam, n, s;
    std::vector<int> G;
};

static long long compute_energy(const int* diff, int v, int lam) {
    long long E = 0;
    for (int d = 1; d < v; ++d) {
        long long df = diff[d] - lam;
        E += df * df;
    }
    return E;
}

static bool verify_solution(const Group& grp, const std::vector<int8_t>& a, int k, int lam) {
    int v = grp.v;
    int nz = 0;
    for (int i = 0; i < v; ++i) nz += (a[i] != 0);
    if (nz != k) return false;
    std::vector<int> diff(v, 0);
    for (int i = 0; i < v; ++i) {
        if (!a[i]) continue;
        for (int j = 0; j < v; ++j) {
            if (!a[j]) continue;
            diff[grp.sub[i * v + j]] += a[i] * a[j];
        }
    }
    if (diff[0] != k) return false;
    for (int d = 1; d < v; ++d) {
        if (diff[d] != lam) return false;
    }
    return true;
}

static bool solve_task(const Task& task, int max_threads, double max_seconds, std::vector<int8_t>& out_a) {
    Group grp;
    grp.init(task.G);
    const int v = grp.v;
    const int k = task.k;
    const int lam = task.lam;
    const int s = task.s;
    const int nP = (k + s) / 2;
    const int nN = (k - s) / 2;

    std::atomic<bool> found{false};
    std::mutex out_mtx;
    auto t_start = std::chrono::steady_clock::now();

    auto worker = [&](int tid) {
        std::mt19937_64 rng((uint64_t)std::chrono::high_resolution_clock::now().time_since_epoch().count() ^ ((uint64_t)tid * 0x9e3779b97f4a7c15ULL));
        std::vector<int8_t> a(v);
        std::vector<int> diff(v), delta(v);
        std::vector<int> touched;
        touched.reserve(4 * v + 8);
        std::vector<int> used(v, 0);
        int stamp = 1;

        while (!found.load(std::memory_order_relaxed)) {
            auto now = std::chrono::steady_clock::now();
            if (std::chrono::duration<double>(now - t_start).count() > max_seconds) break;

            // Initialize random state with exact nP, nN counts
            std::fill(a.begin(), a.end(), 0);
            std::vector<int> perm(v);
            for (int i = 0; i < v; ++i) perm[i] = i;
            std::shuffle(perm.begin(), perm.end(), rng);
            for (int i = 0; i < nP; ++i) a[perm[i]] = 1;
            for (int i = nP; i < nP + nN; ++i) a[perm[i]] = -1;

            std::fill(diff.begin(), diff.end(), 0);
            for (int i = 0; i < v; ++i) {
                if (!a[i]) continue;
                for (int j = 0; j < v; ++j) {
                    if (!a[j]) continue;
                    diff[grp.sub[i * v + j]] += a[i] * a[j];
                }
            }
            long long E = compute_energy(diff.data(), v, lam);
            if (E == 0) {
                std::lock_guard<std::mutex> lk(out_mtx);
                if (!found.load()) { out_a = a; found.store(true); }
                return;
            }

            // Simulated annealing run: up to 150,000 steps per restart
            double T0 = std::max(4.0, (double)k * 0.45);
            double T1 = 0.08;
            const int STEPS = 120000;
            std::uniform_real_distribution<double> u01(0.0, 1.0);
            std::uniform_int_distribution<int> pick_v(0, v - 1);

            for (int step = 0; step < STEPS; ++step) {
                if ((step & 1023) == 0) {
                    if (found.load(std::memory_order_relaxed)) return;
                    auto t2 = std::chrono::steady_clock::now();
                    if (std::chrono::duration<double>(t2 - t_start).count() > max_seconds) return;
                }
                double frac = (double)step / STEPS;
                double T = T0 * std::pow(T1 / T0, frac);

                int u = pick_v(rng);
                int w = pick_v(rng);
                if (a[u] == a[w]) continue;

                int du = (int)a[w] - (int)a[u]; // -2, -1, 1, 2
                int dw = -du;

                // Compute delta exactly: (a + D)(a + D)^-1 - a a^-1 = D a^-1 + a D^-1 + D D^-1
                // Actually: iterate x = 0..v-1 to accumulate delta[d] directly? Even faster:
                // Use a dense local delta array since v <= 128!
                std::fill(delta.begin(), delta.end(), 0);
                const uint8_t* sub_u = &grp.sub[u * v];
                const uint8_t* sub_w = &grp.sub[w * v];
                for (int x = 0; x < v; ++x) {
                    int ax = a[x];
                    if (!ax) continue;
                    // u - x and x - u
                    uint8_t d1 = sub_u[x];
                    uint8_t d2 = grp.sub[x * v + u];
                    delta[d1] += du * ax;
                    delta[d2] += du * ax;
                    // w - x and x - w
                    uint8_t d3 = sub_w[x];
                    uint8_t d4 = grp.sub[x * v + w];
                    delta[d3] += dw * ax;
                    delta[d4] += dw * ax;
                }
                int dudw = du * dw;
                delta[sub_u[w]] += dudw;
                delta[sub_w[u]] += dudw;

                long long dE = 0;
                for (int d = 1; d < v; ++d) {
                    int del = delta[d];
                    if (!del) continue;
                    long long oldv = diff[d] - lam;
                    long long newv = oldv + del;
                    dE += newv * newv - oldv * oldv;
                }

                if (dE <= 0 || u01(rng) < std::exp(-(double)dE / T)) {
                    for (int d = 1; d < v; ++d) {
                        diff[d] += delta[d];
                    }
                    std::swap(a[u], a[w]);
                    E += dE;
                    if (E == 0) {
                        std::lock_guard<std::mutex> lk(out_mtx);
                        if (!found.load()) {
                            out_a = a;
                            found.store(true);
                        }
                        return;
                    }
                }
            }
        }
    };

    std::vector<std::thread> threads;
    for (int i = 0; i < max_threads; ++i) threads.emplace_back(worker, i);
    for (auto& th : threads) th.join();
    if (found.load()) {
        return verify_solution(grp, out_a, k, lam);
    }
    return false;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: sds_search <tasks.txt> <out.txt> [threads=8] [sec_per_task=4.0]\n";
        return 1;
    }
    std::string in_path = argv[1];
    std::string out_path = argv[2];
    int threads = (argc >= 4) ? std::stoi(argv[3]) : 8;
    double sec = (argc >= 5) ? std::stod(argv[4]) : 4.0;

    std::ifstream fin(in_path);
    std::ofstream fout(out_path);
    std::string line;
    int hits = 0, total = 0;
    while (std::getline(fin, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        Task t;
        int nfac;
        iss >> t.name >> t.v >> t.k >> t.lam >> t.s >> nfac;
        t.n = t.k - t.lam;
        t.G.resize(nfac);
        for (int i = 0; i < nfac; ++i) iss >> t.G[i];
        ++total;
        std::vector<int8_t> sol;
        bool ok = solve_task(t, threads, sec, sol);
        if (ok) {
            ++hits;
            std::cout << "[SA HIT] " << t.name << "\n" << std::flush;
            fout << t.name;
            for (int i = 0; i < t.v; ++i) fout << " " << (int)sol[i];
            fout << "\n" << std::flush;
        } else {
            std::cout << "[no hit] " << t.name << "\n" << std::flush;
        }
    }
    std::cout << "Done: " << hits << "/" << total << " solved.\n";
    return 0;
}
