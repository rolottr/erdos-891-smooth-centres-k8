# Erdős Problem #891 — First Exact $k = 8$ Smooth-Centre Census (to $10^{18}$) and 100,000× Extension of $k = 7$ (to $10^{19}$)

**Status:** Partial finite computational advance (100% deterministic smooth-centre sweeps). This does **not** prove or disprove Erdős Problem #891 (the conjecture remains open for every $k \ge 2$).

## Problem Statement

Let $2 = p_1 < p_2 < \dots$ be the primes, $k \ge 2$, and $P_k = p_1 p_2 \cdots p_k$ the $k$-th primorial. Call $n \ge 1$ a **bad start** if $\omega(x) \le k$ (number of distinct prime factors) for every integer $x \in [n, n + P_k)$. Erdős Problem #891 asks whether for every $k \ge 2$ there are only finitely many bad starts $n$.

By the smooth-centre reduction (Lemma 1 in Mauricio Leyva's Dec 2026 submission `9n4ceg`), every interval $[n, n + P_k)$ contains a unique multiple $c$ of $P_k$; if $n$ is bad then $\omega(c) = k$, so $c = m \cdot P_k$ where $m$ is $p_k$-smooth. For each smooth centre $c$, letting $L(c) = \max\{x < c : \omega(x) > k\}$ and $R(c) = \min\{x > c : \omega(x) > k\}$, the bad starts anchored at $c$ are precisely
$$n \in \big[\max(1,\; c - P_k + 1,\; L(c) + 1),\; \min(c,\; R(c) - P_k)\big].$$
In particular, exhibiting **any** pair $(x_L, x_R)$ with $x_L < c < x_R$, $\omega(x_L) \ge k+1$, $\omega(x_R) \ge k+1$, and $x_R - x_L \le P_k$ rigorously proves that centre $c$ produces **zero** bad starts.

## Prior Work & New Frontier

- **Erdős Problem a Day working report (w021):** Verified $k = 2$ through $10^{30}$ (last $4{,}372$) and $k = 3$ through $10^{12}$ (last $8{,}615$).
- **Mauricio Leyva (`erdos-891-smooth-centres`, submission `9n4ceg`, 22 Dec 2026):** Established exact bad-start tables for $k = 3..6$ and the first $k = 7$ record through $X = 10^{14}$ ($32{,}420$ smooth centres, $16{,}313{,}640$ bad starts, last bad $n = 38{,}858{,}820$, last centre $c = 39{,}309{,}270$).
- **This repository:**
  1. Reproduces all baselines $k = 3, 4, 5, 6, 7$ to the exact integer (`k = 3`: 464 / 8,615; `k = 4`: 4,575 / 50,841; `k = 5`: 54,792 / 207,900; `k = 6`: 893,250 / 2,404,710; `k = 7`: 16,313,640 / 38,858,820).
  2. **Extends $k = 7$ ($P_7 = 510{,}510$) by 100,000×** from $10^{14}$ to **$X = 10^{19}$** ($451{,}977$ smooth centres, 100% deterministic): **no new bad starts appear** above $n = 38{,}858{,}820$ (exact total remains $16{,}313{,}640$ across $45$ bad centres).
  3. **Establishes the first exact $k = 8$ ($P_8 = 9{,}699{,}690$) record**, verified 100% deterministically through **$X = 10^{18}$** ($290{,}285$ smooth centres):
     - **Bad centres:** $52$ (complete exact table in `data/bad_k8.csv`)
     - **Total bad starts in $[1, 10^{18}]$:** **$373{,}982{,}280$**
     - **Last bad start in $[1, 10^{18}]$:** **$n = 846{,}111{,}420$**
     - **Last bad centre in $[1, 10^{18}]$:** **$c = 853{,}572{,}720 = 88 \cdot P_8 = 2^4 \cdot 3 \cdot 5 \cdot 7 \cdot 11^2 \cdot 13 \cdot 17 \cdot 19$**

## Summary Table

| $k$ | $P_k$ | Deterministic range $X$ | Smooth centres $\le X+P_k-1$ | Bad centres | Exact bad starts $\le X$ | Last bad $n$ | Last bad centre $c$ | Status |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 3 | 30 | $10^8$ | 634 | 25 | 464 | 8,615 | 8,640 | Baseline match |
| 4 | 210 | $10^8$ | 1,057 | 33 | 4,575 | 50,841 | 51,030 | Baseline match |
| 5 | 2,310 | $10^8$ | 899 | 36 | 54,792 | 207,900 | 207,900 | Baseline match |
| 6 | 30,030 | $10^{10}$ | 2,844 | 39 | 893,250 | 2,404,710 | 2,432,430 | Baseline match |
| **7** | **510,510** | **$10^{19}$** | **451,977** | **45** | **16,313,640** | **38,858,820** | **39,309,270** | **100,000× extension** |
| **8** | **9,699,690** | **$10^{18}$** | **290,285** | **52** | **373,982,280** | **846,111,420** | **853,572,720** | **First $k = 8$ record** |

## Deterministic Witness Mechanism & Dual Independent Engines

For any smooth centre $c = m P_k$ and omitted prime $p_j \mid P_k$, let $Q_j = P_k / p_j$. Every multiple $x = c \pm t Q_j = Q_j (p_j m \pm t)$ already has $k - 1$ distinct prime factors dividing $Q_j$. Thus $\omega(x) \ge k + 1$ whenever $p_j m \pm t$ has at least **two** distinct prime factors not dividing $Q_j$. Since $p_j m \pm t \approx c / Q_j < 2^{64}$ throughout our entire range ($c \le 10^{19}$ for $k=7$, $c \le 10^{18}$ for $k=8$), 64-bit deterministic primality + exact prime-power testing certifies $\omega(x) \ge k + 1$ with **zero probabilistic assumptions**!

Two completely independent C++ engines were executed over the full ranges and agree identically:
1. `src/engine_a_891.cpp` — Recursive DFS smooth-number generator, witness search with $Q_k = P_k/p_k$ then $Q_{k-1} = P_k/p_{k-1}$, Sinclair's 7-base deterministic 64-bit Miller–Rabin, and segmented exact $\omega$-sieve on unresolved centres.
2. `src/engine_b_891.cpp` — Iterative BFS smooth-number generator, witness search with $Q_{k-1}, Q_k, Q_{k-2}$ in different order, 12-base deterministic Miller–Rabin (`2..37`) + exact binary-search integer root `iroot`, and independent exact $\omega$-sieve.

## Fast Deterministic Verifier (`verify.py`)

```sh
python3 verify.py              # Recomputes k=3..5, verifies all 45 k=7 & 52 k=8 bad-centre certificates (< 2 s)
python3 verify.py --self-test  # Control + 3 planted-fault negative controls
```

## Scope Caveat

These results certify exact bad-start counts and last bad starts for $k = 7$ up to $X = 10^{19}$ and $k = 8$ up to $X = 10^{18}$. They do not prove finiteness of bad starts above $X$.
