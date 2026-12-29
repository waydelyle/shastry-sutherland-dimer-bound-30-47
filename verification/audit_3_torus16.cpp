// Clean-room, zero-trust, exact __int128 verifier for the 16-site (4x4 periodic torus)
// spin-1/2 Shastry-Sutherland Hamiltonian at g = 30/47 (and hostile negative control at g = 0.70).
// Built directly from physical spin-1/2 operators on 16 sites (NO 18-spin cluster used!).

#ifdef __APPLE__
#ifndef ACCELERATE_NEW_LAPACK
#define ACCELERATE_NEW_LAPACK
#endif
#include <Accelerate/Accelerate.h>
#else
extern "C" {
void dpotrf_(const char *uplo, const int *n, double *a, const int *lda, int *info);
void dsyevr_(const char *jobz, const char *range, const char *uplo, const int *n,
             double *a, const int *lda, const double *vl, const double *vu,
             const int *il, const int *iu, const double *abstol, int *m,
             double *w, double *z, const int *ldz, int *isuppz,
             double *work, const int *lwork, int *iwork, const int *liwork, int *info);
}
#endif
#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

using i64 = int64_t;
using i128 = __int128_t;
using u128 = __uint128_t;

static std::string to_str(i128 x) {
    if (x == 0) return "0";
    bool neg = x < 0;
    u128 v = neg ? (u128)(-(x + 1)) + 1 : (u128)x;
    std::string s;
    while (v > 0) { s.push_back('0' + (int)(v % 10)); v /= 10; }
    if (neg) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}
static inline i128 i128_abs(i128 x) { return x < 0 ? -x : x; }

static inline int site_id(int a, int b) { return ((a & 3) << 2) | (b & 3); }

static uint16_t apply_T20(uint16_t st) {
    uint16_t nst = 0;
    for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++)
            if ((st >> site_id(a, b)) & 1) nst |= (uint16_t)(1u << site_id(a + 2, b));
    return nst;
}
static uint16_t apply_T02(uint16_t st) {
    uint16_t nst = 0;
    for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++)
            if ((st >> site_id(a, b)) & 1) nst |= (uint16_t)(1u << site_id(a, b + 2));
    return nst;
}
static uint16_t apply_Z(uint16_t st) {
    return (uint16_t)(~st);
}

struct SectorBasis {
    int cx, cy, cz;
    int dim;
    std::vector<std::vector<std::pair<int, int>>> cols;
    std::vector<int> orbit_sz;
};

static bool certify_integer_psd(const std::vector<i64> &A, int n, int shift_bits, i128 &out_margin, double &out_lmin) {
    std::vector<double> M((size_t)n * n);
    auto try_chol = [&](double delta, std::vector<double> &outL) -> bool {
        for (int j = 0; j < n; j++)
            for (int i = j; i < n; i++) {
                double v = (double)A[(size_t)i * n + j];
                if (i == j) v -= delta;
                outL[(size_t)j * n + i] = v;
            }
        char uplo = 'L';
        int info = 0, nn = n;
        dpotrf_(&uplo, &nn, outL.data(), &nn, &info);
        return info == 0;
    };
    if (!try_chol(0.0, M)) { out_lmin = -1.0; return false; }
    double lo = 0.0, hi = 1.0;
    while (try_chol(hi, M)) { lo = hi; hi *= 2.0; if (hi > 1e12) break; }
    for (int it = 0; it < 14; it++) {
        double mid = 0.5 * (lo + hi);
        if (try_chol(mid, M)) lo = mid; else hi = mid;
    }
    out_lmin = lo;
    bool ok = try_chol(0.5 * lo, M);
    assert(ok);

    const double S_dbl = std::ldexp(1.0, shift_bits);
    const i128 S2 = ((i128)1) << (2 * shift_bits);
    std::vector<size_t> row_off(n + 1, 0);
    for (int i = 0; i < n; i++) row_off[i + 1] = row_off[i] + (size_t)(i + 1);
    std::vector<i64> L(row_off[n], 0);
    i128 max_norm_sq = 0;
    for (int i = 0; i < n; i++) {
        i64 *Li = &L[row_off[i]];
        i128 nsq = 0;
        for (int j = 0; j <= i; j++) {
            i64 iv = (i64)std::llround(M[(size_t)j * n + i] * S_dbl);
            Li[j] = iv;
            nsq += (i128)iv * (i128)iv;
        }
        if (nsq > max_norm_sq) max_norm_sq = nsq;
    }
    assert(max_norm_sq < (((i128)1) << 120));

    int nthreads = std::max(1, (int)std::thread::hardware_concurrency());
    std::vector<std::vector<i128>> local_off(nthreads, std::vector<i128>(n, 0));
    std::vector<i128> diag_R(n, 0);
    std::atomic<int> next_i{0};
    std::vector<std::thread> threads;
    for (int t = 0; t < nthreads; t++) {
        threads.emplace_back([&, t]() {
            auto &off = local_off[t];
            while (true) {
                int i = next_i.fetch_add(1);
                if (i >= n) break;
                const i64 *Li = &L[row_off[i]];
                const i64 *A_row = &A[(size_t)i * n];
                i128 row_off_i = 0;
                for (int j = 0; j < i; j++) {
                    const i64 *Lj = &L[row_off[j]];
                    i128 s = 0;
                    for (int k = 0; k <= j; k++) s += (i128)Li[k] * (i128)Lj[k];
                    i128 aij = i128_abs(S2 * (i128)A_row[j] - s);
                    row_off_i += aij;
                    off[j] += aij;
                }
                off[i] += row_off_i;
                i128 sd = 0;
                for (int k = 0; k <= i; k++) sd += (i128)Li[k] * (i128)Li[k];
                diag_R[i] = S2 * (i128)A_row[i] - sd;
            }
        });
    }
    for (auto &th : threads) th.join();

    i128 min_m = 0;
    for (int i = 0; i < n; i++) {
        i128 off_i = 0;
        for (int t = 0; t < nthreads; t++) off_i += local_off[t][i];
        i128 m = diag_R[i] - off_i;
        if (i == 0 || m < min_m) min_m = m;
    }
    out_margin = min_m;
    return min_m > 0;
}

static bool find_neg_witness(const std::vector<i64> &A, int n, i128 &out_vAv, i128 &out_vv) {
    std::vector<double> M((size_t)n * n);
    for (int j = 0; j < n; j++)
        for (int i = j; i < n; i++)
            M[(size_t)j * n + i] = (double)A[(size_t)i * n + j];
    char jobz = 'V', range = 'I', uplo = 'L';
    int nn = n, il = 1, iu = 1, m = 0, ldz = n, info = 0;
    double vl = 0, vu = 0, abstol = 0;
    std::vector<double> w(n), z(n);
    std::vector<int> isuppz(2 * n);
    int lwork = -1, liwork = -1;
    double wk = 0; int iwk = 0;
    dsyevr_(&jobz, &range, &uplo, &nn, M.data(), &nn, &vl, &vu, &il, &iu, &abstol,
            &m, w.data(), z.data(), &ldz, isuppz.data(), &wk, &lwork, &iwk, &liwork, &info);
    lwork = (int)wk; liwork = iwk;
    std::vector<double> work(lwork); std::vector<int> iwork(liwork);
    dsyevr_(&jobz, &range, &uplo, &nn, M.data(), &nn, &vl, &vu, &il, &iu, &abstol,
            &m, w.data(), z.data(), &ldz, isuppz.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0 || m < 1) return false;
    std::vector<i64> v(n);
    i128 vv = 0;
    for (int i = 0; i < n; i++) { v[i] = (i64)std::llround(z[i] * 1e6); vv += (i128)v[i]*v[i]; }
    i128 vAv = 0;
    for (int i = 0; i < n; i++) {
        i128 dot = 0;
        for (int j = 0; j < n; j++) dot += (i128)A[(size_t)i * n + j] * v[j];
        vAv += (i128)v[i] * dot;
    }
    out_vAv = vAv; out_vv = vv;
    return vAv < 0;
}

int main() {
    // 1. Build exact 4x4 Shastry-Sutherland dimer & square edges
    std::vector<std::pair<int, int>> dimers, sq_edges;
    std::array<bool, 16> covered{};
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            sq_edges.push_back({site_id(i, j), site_id(i + 1, j)});
            sq_edges.push_back({site_id(i, j), site_id(i, j + 1)});
            if (((i + j) & 1) == 0) {
                int s1, s2;
                if ((i & 1) == 0) { s1 = site_id(i + 1, j + 1); s2 = site_id(i, j); }
                else              { s1 = site_id(i + 1, j);     s2 = site_id(i, j + 1); }
                assert(!covered[s1] && !covered[s2]);
                covered[s1] = covered[s2] = true;
                dimers.push_back({s1, s2});
            }
        }
    }
    assert(dimers.size() == 8 && sq_edges.size() == 32);

    // 2. Enumerate S_z = 0 subspace of 16 spins: C(16, 8) = 12,870
    std::vector<uint16_t> states;
    std::vector<int> state_to_idx(1 << 16, -1);
    for (uint32_t st = 0; st < (1u << 16); st++) {
        if (__builtin_popcount(st) == 8) {
            state_to_idx[st] = (int)states.size();
            states.push_back((uint16_t)st);
        }
    }
    assert(states.size() == 12870);

    // 3. Build explicit dimer-singlet product state |D_16> (256 entries of +-1)
    std::vector<int> vac_vec(states.size(), 0);
    for (uint32_t mask = 0; mask < (1u << 8); mask++) {
        uint16_t st = 0;
        int sgn = 1;
        for (int d = 0; d < 8; d++) {
            if ((mask >> d) & 1) { st |= (uint16_t)(1u << dimers[d].second); sgn = -sgn; }
            else                 { st |= (uint16_t)(1u << dimers[d].first); }
        }
        int idx = state_to_idx[st];
        assert(idx >= 0);
        vac_vec[idx] = sgn;
    }

    // 4. Build Z_2^3 = <T20, T02, Z> sectors
    std::vector<std::array<int, 8>> g_act(states.size());
    for (int idx = 0; idx < (int)states.size(); idx++) {
        uint16_t st = states[idx];
        for (int g = 0; g < 8; g++) {
            uint16_t cur = st;
            if (g & 1) cur = apply_Z(cur);
            if (g & 2) cur = apply_T02(cur);
            if (g & 4) cur = apply_T20(cur);
            g_act[idx][g] = state_to_idx[cur];
            assert(g_act[idx][g] >= 0);
        }
    }
    std::vector<bool> vis(states.size(), false);
    std::vector<SectorBasis> secs(8);
    for (int chi = 0; chi < 8; chi++) {
        secs[chi].cx = (chi & 4) ? -1 : +1;
        secs[chi].cy = (chi & 2) ? -1 : +1;
        secs[chi].cz = (chi & 1) ? -1 : +1;
    }
    for (int idx = 0; idx < (int)states.size(); idx++) {
        if (vis[idx]) continue;
        std::vector<int> orb;
        for (int g = 0; g < 8; g++) {
            int dst = g_act[idx][g];
            if (!vis[dst]) { vis[dst] = true; orb.push_back(dst); }
        }
        int orb_sz = (int)orb.size(), stab = 8 / orb_sz;
        for (int chi = 0; chi < 8; chi++) {
            std::unordered_map<int, int> vec;
            for (int g = 0; g < 8; g++) {
                int cv = 1;
                if ((g & 4) && secs[chi].cx == -1) cv = -cv;
                if ((g & 2) && secs[chi].cy == -1) cv = -cv;
                if ((g & 1) && secs[chi].cz == -1) cv = -cv;
                vec[g_act[idx][g]] += cv;
            }
            std::vector<std::pair<int, int>> col;
            for (const auto &[dst, v] : vec) {
                if (v != 0) { assert(v == stab || v == -stab); col.push_back({dst, v / stab}); }
            }
            if (!col.empty()) {
                std::sort(col.begin(), col.end());
                secs[chi].cols.push_back(std::move(col));
                secs[chi].orbit_sz.push_back(orb_sz);
            }
        }
    }
    int tot_dim = 0;
    for (int chi = 0; chi < 8; chi++) { secs[chi].dim = (int)secs[chi].cols.size(); tot_dim += secs[chi].dim; }
    assert(tot_dim == 12870);

    // Helper: build sparse rows of M(p/q) = 4*q * B_16(p/q) = q * sum_d (4 S.S + 3) + p * sum_sq (4 S.S)
    auto build_H = [&](i64 p_num, i64 q_den) {
        std::vector<std::vector<std::pair<int, i64>>> rows(states.size());
        for (int col = 0; col < (int)states.size(); col++) {
            uint16_t st = states[col];
            std::unordered_map<int, i64> acc;
            for (const auto &[u, v] : dimers) {
                int bu = (st >> u) & 1, bv = (st >> v) & 1;
                if (bu == bv) {
                    acc[col] += 4 * q_den;
                } else {
                    acc[col] += 2 * q_den;
                    uint16_t nst = st ^ (uint16_t)((1u << u) | (1u << v));
                    acc[state_to_idx[nst]] += 2 * q_den;
                }
            }
            for (const auto &[u, v] : sq_edges) {
                int bu = (st >> u) & 1, bv = (st >> v) & 1;
                if (bu == bv) {
                    acc[col] += p_num;
                } else {
                    acc[col] -= p_num;
                    uint16_t nst = st ^ (uint16_t)((1u << u) | (1u << v));
                    acc[state_to_idx[nst]] += 2 * p_num;
                }
            }
            for (const auto &[r, val] : acc) if (val != 0) rows[col].push_back({r, val});
        }
        return rows;
    };

    // Build M(30/47) = 188 * B_16(30/47)
    auto H_rows = build_H(30, 47);

    // Verify exact vacuum eigenstate: M(30/47) |D_16> == 0!
    for (int i = 0; i < (int)states.size(); i++) {
        i64 sum = 0;
        for (const auto &[j, v] : H_rows[i]) sum += v * vac_vec[j];
        assert(sum == 0);
    }
    std::cout << "=== CHECK 3b: Independent Exact 16-Site (4x4 Periodic Torus) Verification ===\n";
    std::cout << "PASS: |D_16> is an EXACT zero-energy eigenstate of 188 * B_{4x4}(30/47) (E_0 = -6, e_0 = -3/8).\n";

    // Project |D_16> onto each sector: verify it lies purely in sector 0 (+1,+1,+1)!
    std::vector<i64> u0(secs[0].dim, 0);
    for (int chi = 0; chi < 8; chi++) {
        for (int j = 0; j < secs[chi].dim; j++) {
            i64 dot = 0;
            for (const auto &[r, s] : secs[chi].cols[j]) dot += (i64)s * vac_vec[r];
            if (chi == 0) u0[j] = dot;
            else assert(dot == 0);
        }
    }
    std::cout << "PASS: |D_16> lies purely in sector 0 (+1,+1,+1); orthogonal to sectors 1..7.\n";

    // Certify all 8 sectors (lifting ONLY the 1D vacuum kernel in sector 0 via + 1 * u0 * u0^T)
    int total_cert = 0;
    for (int chi = 0; chi < 8; chi++) {
        int n = secs[chi].dim;
        std::vector<int> st_col(states.size(), -1), st_sgn(states.size(), 0);
        for (int j = 0; j < n; j++)
            for (const auto &[r, s] : secs[chi].cols[j]) { st_col[r] = j; st_sgn[r] = s; }

        std::vector<i64> A((size_t)n * n, 0);
        for (int j = 0; j < n; j++) {
            std::unordered_map<int, i64> hv;
            for (const auto &[st_i, sgn] : secs[chi].cols[j])
                for (const auto &[r, v] : H_rows[st_i]) hv[r] += (i64)sgn * v;
            for (const auto &[r, val] : hv) {
                if (val == 0) continue;
                int ci = st_col[r];
                assert(ci >= 0); // exact invariance!
                A[(size_t)ci * n + j] += (i64)st_sgn[r] * val;
            }
        }
        if (chi == 0) {
            // Verify A * D_0^{-1} * u0 == 0? Wait: u0 = F_0^T |D>, and since |D> in col(F_0),
            // |D> = F_0 (D_0^{-1} u0), so A (D_0^{-1} u0) = F_0^T H |D> = 0!
            // Adding u0 * u0^T adds <D | F_0 w>^2, lifting ONLY the 1D span of |D> without altering |D>^\perp!
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    A[(size_t)i * n + j] += u0[i] * u0[j];
        }
        i128 margin = 0;
        double lmin = 0;
        bool ok = certify_integer_psd(A, n, 26, margin, lmin);
        assert(ok);
        total_cert += n;
        std::cout << "  4x4 Sector " << chi << " (n=" << std::setw(4) << n
                  << (chi == 0 ? ", 1D vac lifted" : "               ")
                  << "): exact __int128 margin=" << to_str(margin)
                  << " (approx_lmin=" << std::fixed << std::setprecision(2) << lmin << ") -> PASS\n";
    }
    assert(total_cert == 12870);
    std::cout << "PASS ALL 12,870 S_z=0 DIRECTIONS ON 4x4 TORUS AT g = 30/47 CERTIFIED (unique ground state |D_16>)!\n";

    // Negative control on 4x4 torus at g = 7/10 = 0.70 (where true ground state is NOT dimer singlet!)
    auto H70 = build_H(7, 10);
    int n0 = secs[0].dim;
    std::vector<int> st_col(states.size(), -1), st_sgn(states.size(), 0);
    for (int j = 0; j < n0; j++)
        for (const auto &[r, s] : secs[0].cols[j]) { st_col[r] = j; st_sgn[r] = s; }
    std::vector<i64> A70((size_t)n0 * n0, 0);
    for (int j = 0; j < n0; j++) {
        std::unordered_map<int, i64> hv;
        for (const auto &[st_i, sgn] : secs[0].cols[j])
            for (const auto &[r, v] : H70[st_i]) hv[r] += (i64)sgn * v;
        for (const auto &[r, val] : hv) {
            if (val != 0) A70[(size_t)st_col[r] * n0 + j] += (i64)st_sgn[r] * val;
        }
    }
    i128 vAv = 0, vv = 0;
    bool neg = find_neg_witness(A70, n0, vAv, vv);
    assert(neg);
    std::cout << "PASS 4x4 Negative Control (g = 7/10 = 0.70, sector 0): STRICTLY INDEFINITE! Exact v^T A v = "
              << to_str(vAv) << " < 0 (dimer state is NOT ground state at g=0.70).\n";
    return 0;
}
