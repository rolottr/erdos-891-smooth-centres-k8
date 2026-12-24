#include <bits/stdc++.h>
#include <thread>
using namespace std;

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)((__uint128_t)a * b % m);
}
static inline uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1 % m;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}
static bool is_prime_u64(uint64_t n) {
    if (n < 2) return false;
    static const uint64_t small[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (uint64_t p : small) {
        if (n == p) return true;
        if (n % p == 0) return false;
    }
    uint64_t d = n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; ++s; }
    static const uint64_t bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022ULL};
    for (uint64_t a : bases) {
        if (a % n == 0) continue;
        uint64_t x = powmod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; ++r) {
            x = mulmod(x, x, n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}
static bool is_prime_power_u64(uint64_t n) {
    if (n < 2) return false;
    if (is_prime_u64(n)) return true;
    for (int e = 2; e <= 63; ++e) {
        long double r = powl((long double)n, 1.0L / e);
        uint64_t b = (uint64_t)llround(r);
        if (b < 2) break;
        for (uint64_t cand = (b > 2 ? b - 1 : 2); cand <= b + 1; ++cand) {
            __uint128_t p = 1;
            bool ov = false;
            for (int i = 0; i < e; ++i) { p *= cand; if (p > n) { ov = true; break; } }
            if (!ov && (uint64_t)p == n) return is_prime_u64(cand);
        }
    }
    return false;
}
static bool has_omega_ge2_outside(uint64_t n, const vector<uint64_t>& trial_ps, uint64_t excl_max, uint64_t excl_extra = 0) {
    int cnt = 0;
    for (uint64_t p : trial_ps) {
        if (n % p == 0) {
            while (n % p == 0) n /= p;
            if (p > excl_max && p != excl_extra) {
                cnt++;
                if (cnt >= 2) return true;
            }
        }
    }
    if (n == 1) return cnt >= 2;
    if (cnt >= 1) return true;
    return !is_prime_power_u64(n);
}
static void gen_smooth(int idx, uint64_t cur, uint64_t lim, const vector<uint64_t>& ps, vector<uint64_t>& out) {
    out.push_back(cur);
    for (int i = idx; i < (int)ps.size(); ++i) {
        if (cur <= lim / ps[i]) gen_smooth(i, cur * ps[i], lim, ps, out);
    }
}
static vector<uint8_t> exact_omega_segment(uint64_t L, uint64_t R, const vector<uint64_t>& primes) {
    uint64_t len = R - L + 1;
    vector<uint64_t> rem(len);
    vector<uint8_t> om(len, 0);
    for (uint64_t i = 0; i < len; ++i) rem[i] = L + i;
    for (uint64_t p : primes) {
        if (p * p > R) break;
        uint64_t start = ((L + p - 1) / p) * p;
        for (uint64_t m = start; m <= R; m += p) {
            uint64_t idx = m - L;
            om[idx]++;
            uint64_t r = rem[idx];
            while (r % p == 0) r /= p;
            rem[idx] = r;
        }
    }
    for (uint64_t i = 0; i < len; ++i) if (rem[i] > 1) om[i]++;
    return om;
}

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    int k = stoi(argv[1]);
    uint64_t X = stoull(argv[2]);
    string dump_csv = (argc >= 4) ? argv[3] : "";
    static const uint64_t ALL_P[] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199};
    vector<uint64_t> pk_primes(ALL_P, ALL_P + k);
    uint64_t Pk = 1;
    for (uint64_t p : pk_primes) Pk *= p;
    uint64_t pk = pk_primes[k - 1];
    uint64_t pkm1 = pk_primes[k - 2];

    uint64_t c_lim = X + Pk - 1;
    vector<uint64_t> ms;
    gen_smooth(0, 1, c_lim / Pk, pk_primes, ms);
    sort(ms.begin(), ms.end());
    vector<uint64_t> fast_ps(ALL_P, ALL_P + sizeof(ALL_P)/sizeof(ALL_P[0]));

    // Phase 1: Parallel fast witness exclusion using Q1 = Pk/pk (and fallback Q2 = Pk/pkm1)
    vector<uint64_t> unresolved;
    mutex mtx;
    int N_THREADS = 4;
    auto worker = [&](int tid) {
        vector<uint64_t> local_u;
        for (size_t idx = tid; idx < ms.size(); idx += N_THREADS) {
            uint64_t m = ms[idx];
            // Try Q1 = Pk / pk (step Q1, need tL + tR <= pk)
            uint64_t base1 = pk * m;
            uint64_t tR = 0;
            for (uint64_t t = 1; t < pk; ++t) {
                if (has_omega_ge2_outside(base1 + t, fast_ps, pkm1)) { tR = t; break; }
            }
            bool excl = false;
            if (tR > 0) {
                for (uint64_t t = 1; t <= pk - tR; ++t) {
                    if (t < base1 && has_omega_ge2_outside(base1 - t, fast_ps, pkm1)) { excl = true; break; }
                }
            }
            if (!excl) {
                // Fallback Q2 = Pk / pkm1 (step Q2, need tL + tR <= pkm1; factors already include p_1..p_{k-2} and pk!)
                uint64_t base2 = pkm1 * m;
                uint64_t tR2 = 0;
                uint64_t excl_max2 = (k >= 3) ? pk_primes[k - 3] : 1;
                for (uint64_t t = 1; t < pkm1; ++t) {
                    if (has_omega_ge2_outside(base2 + t, fast_ps, excl_max2, pk)) { tR2 = t; break; }
                }
                if (tR2 > 0) {
                    for (uint64_t t = 1; t <= pkm1 - tR2; ++t) {
                        if (t < base2 && has_omega_ge2_outside(base2 - t, fast_ps, excl_max2, pk)) { excl = true; break; }
                    }
                }
            }
            if (!excl) local_u.push_back(m);
        }
        lock_guard<mutex> lk(mtx);
        unresolved.insert(unresolved.end(), local_u.begin(), local_u.end());
    };
    vector<thread> ths;
    for (int t = 0; t < N_THREADS; ++t) ths.emplace_back(worker, t);
    for (auto &t : ths) t.join();
    sort(unresolved.begin(), unresolved.end());

    uint64_t max_c_exact = 0;
    for (uint64_t m : unresolved) max_c_exact = max<uint64_t>(max_c_exact, m * Pk);
    uint64_t sq_lim = (uint64_t)sqrtl((long double)(max_c_exact + Pk)) + 100;
    vector<uint64_t> sieve_primes;
    {
        vector<bool> comp(sq_lim + 1, false);
        for (uint64_t i = 2; i <= sq_lim; ++i) {
            if (!comp[i]) {
                sieve_primes.push_back(i);
                for (uint64_t j = i * i; j <= sq_lim; j += i) comp[j] = true;
            }
        }
    }

    vector<pair<uint64_t,uint64_t>> intervals;
    for (uint64_t m : unresolved) {
        uint64_t c = m * Pk;
        uint64_t L = (c >= Pk) ? (c - Pk + 1) : 1;
        uint64_t R = c + Pk - 1;
        if (!intervals.empty() && L <= intervals.back().second + 1)
            intervals.back().second = max<uint64_t>(intervals.back().second, R);
        else
            intervals.push_back({L, R});
    }

    struct Row { uint64_t m, c, Lc, Rc, nlo, nhi, cnt; };
    vector<Row> bad_rows;
    uint64_t total_bad = 0, last_bad_n = 0, last_bad_c = 0;
    size_t u_ptr = 0;
    for (auto &iv : intervals) {
        uint64_t L = iv.first, R = iv.second;
        vector<uint8_t> om = exact_omega_segment(L, R, sieve_primes);
        while (u_ptr < unresolved.size()) {
            uint64_t m = unresolved[u_ptr];
            uint64_t c = m * Pk;
            if (c > R) break;
            uint64_t Lc = 0;
            uint64_t lo_x = (c >= Pk) ? (c - Pk + 1) : 1;
            for (uint64_t x = c - 1; x >= lo_x; --x) {
                if (om[x - L] > k) { Lc = x; break; }
                if (x == lo_x) break;
            }
            uint64_t Rc = c + Pk;
            for (uint64_t x = c + 1; x <= c + Pk - 1; ++x) {
                if (om[x - L] > k) { Rc = x; break; }
            }
            uint64_t n_lo = max<uint64_t>(1, max<uint64_t>(c >= Pk ? c - Pk + 1 : 1, Lc + 1));
            uint64_t n_hi = min<uint64_t>(X, min<uint64_t>(c, Rc >= Pk ? Rc - Pk : 0));
            if (n_hi >= n_lo) {
                uint64_t cnt = n_hi - n_lo + 1;
                total_bad += cnt;
                bad_rows.push_back({m, c, Lc, Rc, n_lo, n_hi, cnt});
                if (n_hi > last_bad_n) { last_bad_n = n_hi; last_bad_c = c; }
            }
            u_ptr++;
        }
    }
    if (!dump_csv.empty()) {
        ofstream f(dump_csv);
        f << "m,c,L_c,R_c,n_lo,n_hi,count\n";
        for (auto &r : bad_rows)
            f << r.m << "," << r.c << "," << r.Lc << "," << r.Rc << "," << r.nlo << "," << r.nhi << "," << r.cnt << "\n";
    }
    cout << "ENGINE=A k=" << k << " Pk=" << Pk << " X=" << X
         << " smooth_centres=" << ms.size()
         << " unresolved_p1=" << unresolved.size()
         << " bad_centres=" << bad_rows.size()
         << " bad_starts=" << total_bad
         << " last_bad_n=" << last_bad_n
         << " last_bad_c=" << last_bad_c << "\n";
    return 0;
}
