# Square-Root Spectral Radii and Maximum Degrees of Unicyclic Graphs (`arXiv:2611.28588`)

Sharp universal spectral-radius bound and explicit degree realizations for **Problem 2** (*Square-root spectral radii of unicyclic graphs*) of Fengming Dong, *Spectral radii of connected graphs with prescribed maximum degree* ([arXiv:2611.28588](https://arxiv.org/abs/2611.28588), November 2026).

## Main Results

Problem 2 of `arXiv:2611.28588` asks: for a nonsquare integer $k \ge 5$ and an even integer $m \ge 4$, determine all integers $r$ for which there exists a unicyclic graph $G$ of cycle length $m$ with adjacency spectral radius $\rho(G) = \sqrt{k}$ and maximum degree $\Delta(G) = r$. The paper notes the elementary range $\lceil \sqrt{k} \rceil \le r \le k - 1$ and constructs a single value $r = k - 2$.

We prove:

1. **Theorem 1 (Sharp universal lower bound for all finite unicyclic graphs):** For every integer $r \ge 3$ and every finite connected unicyclic graph $G$ with $\Delta(G) \le r$,
   $$\rho(G) < 2\sqrt{r - 1}.$$
   The proof is a 5-line Collatz–Wielandt argument using the positive test vector $w(v) = (r - 1)^{-\mathrm{dist}(v, C)/2}$. Consequently, every realizing maximum degree $r$ for $\rho(G) = \sqrt{k}$ must satisfy
   $$\left\lfloor \frac{k}{4} \right\rfloor + 2 \le r \le k - 1,$$
   ruling out the entire sub-threshold range $\lceil \sqrt{k} \rceil \le r \le \lfloor k/4 \rfloor + 1$.
2. **Theorem 2 (Exact realization of the upper endpoint $r = k - 1$):** For every nonsquare $k \ge 5$ and every even $m \ge 4$, there exists a unicyclic graph of cycle length $m$ with $\rho(G) = \sqrt{k}$ and $\Delta(G) = k - 1$, constructed via explicit positive integer eigenvectors on the bipartition $A \sqcup B$.
3. **Theorem 3 (Explicit realization of the entire upper half $\lceil (k + 1)/2 \rceil \le r \le k - 1$):** For every nonsquare $k \ge 5$, every even $m \ge 4$, and every integer $r$ with $\lceil (k + 1)/2 \rceil \le r \le k - 1$, there exists an explicit unicyclic graph of cycle length $m$ with $\rho(G) = \sqrt{k}$ and $\Delta(G) = r$.
4. **Corollary 1 (Complete classification for $k \in \{5, 6, 7, 8\}$):** For $k \in \{5, 6, 7, 8\}$ and every even $m \ge 4$, the realizable maximum degrees are **precisely** all integers $r$ with $\lfloor k/4 \rfloor + 2 \le r \le k - 1$ (namely $\{3,4\}$ for $k=5$, $\{3,4,5\}$ for $k=6$, $\{3,4,5,6\}$ for $k=7$, and $\{4,5,6,7\}$ for $k=8$).

## What Remains Open

- Realizability of the lower-half range $\lfloor k/4 \rfloor + 2 \le r \le \lfloor k/2 \rfloor$ for nonsquare $k \ge 10$ (where deeper non-uniform rooted trees are required; e.g. $k = 7, r = 3$ already requires a depth-3 tree).

## Proof vs. Computation

- **Analytic proofs** of Theorems 1–3 and Corollary 1 (for $k \in \{5, 6, 8\}$ and $k = 7, r \in \{4, 5, 6\}$) are completely self-contained in [`proof.tex`](proof.tex).
- **Computational verification** in [`verify.py`](verify.py) and [`test_verify.py`](test_verify.py) builds the explicit graphs and checks:
  - exact eigenvector equation $A x = \sqrt{k}\, x$ (in exact rational arithmetic for $y_a, y_b$ plus numerical eigenvalue check $|\rho(A) - \sqrt{k}| < 10^{-11}$), unicyclicity, cycle length $m$, and exact maximum degree $\Delta(G) = r$ for all nonsquare $5 \le k \le 24$, $m \in \{4, 6, 8\}$, and all $r \in [\lceil (k+1)/2 \rceil, k - 1]$;
  - explicit finite tree witness for $k = 7, r = 3$ and all $m \in \{4, 6, 8\}$;
  - Collatz–Wielandt bound $\rho(G) < 2\sqrt{r - 1}$ on random unicyclic graphs and deep regular-tree attachments.

## Running Verification

```bash
python3 -W error verify.py
python3 -W error -m unittest -v test_verify.py
```
