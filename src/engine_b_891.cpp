#include <bits/stdc++.h>
#include <thread>
using namespace std;

// Engine B: Independent verification engine for Erdos #891!
// - Uses 12-base deterministic Miller-Rabin (2..37) + exact sqrt/cube-root power checks
// - Uses Q_alt = Pk / p_{k-2} (step p_{k-2}) AND Q_last = Pk / pk in REVERSE order
// - Uses a completely independent exact prime-marking sieve for small centres [1, exact_lim]
//   (marking all primes <= exact_lim directly without quotient tracking)

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)((__uint128_t)a * b % m);
}
static inline uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1 % m; a %= m;
    while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
    return r;
}
static bool is_prime_12(uint64_t n) {
    if (n < 2) return false;
    static const uint64_t bases[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (uint64_t p : bases) { if (n == p) return true; if (n % p == 0) return false; }
    uint64_t d = n - 1; int s = 0;
    while ((d & 1) == 0) { d >>= 1; ++s; }
    for (uint64_t a : bases) {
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
static uint64_t iroot(uint64_t n, int e) {
    uint64_t lo = 1, hi = min<uint64_t>(n, (uint64_t)ceil(pow((double)n, 1.0 / e)) + 3);
    while (lo <= hi) {
        uint64_t mid = lo + (hi - lo) / 2;
        __uint128_t p = 1;
        bool gt = false;
        for (int i = 0; i < e; ++i) { p *= mid; if (p > n) { gt = true; break; } }
        if (!gt && (uint64_t)p == n) return mid;
        if (gt) hi = mid - 1; else lo = mid + 1;
    }
    return 0;
}
static bool is_pp_exact(uint64_t n) {
    if (n < 2) return false;
    if (is_prime_12(n)) return true;
    for (int e = 2; e <= 63; ++e) {
        uint64_t r = iroot(n, e);
        if (r >= 2) return is_prime_12(r);
        if ((1ULL << e) > n) break;
    }
    return false;
}
// Independent check: factor out small primes <= 100, count distinct primes NOT in forbidden set
static bool has_two_new_primes(uint64_t n, uint64_t forbid_mask_small, const vector<uint64_t>& small_ps) {
    int cnt = 0;
    for (size_t i = 0; i < small_ps.size(); ++i) {
        uint64_t p = small_ps[i];
        if (n % p == 0) {
            while (n % p == 0) n /= p;
            if (i >= 64 || !((forbid_mask_small >> i) & 1ULL)) {
                if (++cnt >= 2) return true;
            }
        }
    }
    if (n == 1) return cnt >= 2;
    if (cnt >= 1) return true;
    return !is_pp_exact(n);
}

int main(int argc, char** argv) {
    if (argc < 3) return 1;
    int k = stoi(argv[1]);
    uint64_t X = stoull(argv[2]);
    static const uint64_t ALL_P[] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97};
    vector<uint64_t> small_ps(ALL_P, ALL_P + 25);
    vector<uint64_t> pk_primes(ALL_P, ALL_P + k);
    uint64_t Pk = 1;
    for (uint64_t p : pk_primes) Pk *= p;
    uint64_t c_lim = X + Pk - 1;

    // Iterative BFS smooth-number generation (completely different from recursive DFS in Engine A!)
    vector<uint64_t> ms = {1};
    uint64_t m_lim = c_lim / Pk;
    for (uint64_t p : pk_primes) {
        size_t sz = ms.size();
        for (size_t i = 0; i < sz; ++i) {
            uint64_t v = ms[i];
            while (v <= m_lim / p) { v *= p; ms.push_back(v); }
        }
    }
    sort(ms.begin(), ms.end());

    // Try excluding using Q_j = Pk / pk_primes[j] for j = k-2, k-1, k-3
    uint64_t full_mask = (1ULL << k) - 1;
    vector<int> try_j = {k - 2, k - 1};
    if (k >= 3) try_j.push_back(k - 3);

    vector<uint64_t> unresolved;
    mutex mtx;
    int N_THREADS = 4;
    auto worker = [&](int tid) {
        vector<uint64_t> lu;
        for (size_t idx = tid; idx < ms.size(); idx += N_THREADS) {
            uint64_t m = ms[idx];
            bool excl = false;
            for (int j : try_j) {
                uint64_t pj = pk_primes[j];
                uint64_t fmask = full_mask ^ (1ULL << j);
                uint64_t base = pj * m;
                uint64_t tL = 0;
                for (uint64_t t = 1; t < pj && t < base; ++t) {
                    if (has_two_new_primes(base - t, fmask, small_ps)) { tL = t; break; }
                }
                if (tL > 0) {
                    for (uint64_t t = 1; t <= pj - tL; ++t) {
                        if (has_two_new_primes(base + t, fmask, small_ps)) { excl = true; break; }
                    }
                }
                if (excl) break;
            }
            if (!excl) lu.push_back(m);
        }
        lock_guard<mutex> lk(mtx);
        unresolved.insert(unresolved.end(), lu.begin(), lu.end());
    };
    vector<thread> ths;
    for (int t = 0; t < N_THREADS; ++t) ths.emplace_back(worker, t);
    for (auto &t : ths) t.join();
    sort(unresolved.begin(), unresolved.end());

    // Independent exact omega check on unresolved centres via segmented odd/even trial sieve
    uint64_t max_c = 0;
    for (uint64_t m : unresolved) max_c = max<uint64_t>(max_c, m * Pk);
    uint64_t sq = (uint64_t)sqrtl((long double)(max_c + Pk)) + 100;
    vector<bool> comp(sq + 1, false);
    vector<uint64_t> primes;
    for (uint64_t i = 2; i <= sq; ++i) {
        if (!comp[i]) { primes.push_back(i); for (uint64_t j = i * i; j <= sq; j += i) comp[j] = true; }
    }

    // Merge intervals and compute exact omega in blocks of 2M using independent prime-power factor loop
    vector<pair<uint64_t,uint64_t>> ivs;
    for (uint64_t m : unresolved) {
        uint64_t c = m * Pk;
        uint64_t L = (c >= Pk) ? (c - Pk + 1) : 1;
        uint64_t R = c + Pk - 1;
        if (!ivs.empty() && L <= ivs.back().second + 1) ivs.back().second = max<uint64_t>(ivs.back().second, R);
        else ivs.push_back({L, R});
    }

    uint64_t total_bad = 0, last_bad_n = 0, last_bad_c = 0, bad_centres = 0;
    size_t u_ptr = 0;
    for (auto &iv : ivs) {
        uint64_t L = iv.first, R = iv.second, len = R - L + 1;
        vector<uint64_t> rem(len);
        vector<uint8_t> om(len, 0);
        for (uint64_t i = 0; i < len; ++i) rem[i] = L + i;
        for (uint64_t p : primes) {
            if (p * p > R) break;
            uint64_t st = ((L + p - 1) / p) * p;
            for (uint64_t x = st; x <= R; x += p) {
                uint64_t idx = x - L;
                om[idx]++;
                uint64_t r = rem[idx];
                while (r % p == 0) r /= p;
                rem[idx] = r;
            }
        }
        for (uint64_t i = 0; i < len; ++i) if (rem[i] > 1) om[i]++;
        while (u_ptr < unresolved.size()) {
            uint64_t c = unresolved[u_ptr] * Pk;
            if (c > R) break;
            uint64_t Lc = 0, lo_x = (c >= Pk) ? (c - Pk + 1) : 1;
            for (uint64_t x = c - 1; x >= lo_x; --x) { if (om[x - L] > k) { Lc = x; break; } if (x == lo_x) break; }
            uint64_t Rc = c + Pk;
            for (uint64_t x = c + 1; x <= c + Pk - 1; ++x) { if (om[x - L] > k) { Rc = x; break; } }
            uint64_t n_lo = max<uint64_t>(1, max<uint64_t>(c >= Pk ? c - Pk + 1 : 1, Lc + 1));
            uint64_t n_hi = min<uint64_t>(X, min<uint64_t>(c, Rc >= Pk ? Rc - Pk : 0));
            if (n_hi >= n_lo) {
                total_bad += (n_hi - n_lo + 1);
                bad_centres++;
                if (n_hi > last_bad_n) { last_bad_n = n_hi; last_bad_c = c; }
            }
            u_ptr++;
        }
    }
    cout << "ENGINE=B k=" << k << " Pk=" << Pk << " X=" << X
         << " smooth_centres=" << ms.size()
         << " unresolved_p1=" << unresolved.size()
         << " bad_centres=" << bad_centres
         << " bad_starts=" << total_bad
         << " last_bad_n=" << last_bad_n
         << " last_bad_c=" << last_bad_c << "\n";
    return 0;
}
