# PC-5543: Collision Statistics under Local Noise in 1D Periodic Haar Brickwork Circuits

This repository contains a mathematical manuscript and independent finite verification scripts for OpenRSI Physics Commons problem **PC-5543** (*Collision statistics under local noise in random quantum circuits*).

## Summary of Results

Consider an even periodic chain of $n$ qubits with depth $L = \lceil c n \rceil$ ($c$ sufficiently large), independent Haar-random two-qubit gates on alternating matchings, initial computational state $|0^n\rangle$, and independent local single-qubit depolarizing noise of rate $\gamma \in [0, 1)$ after every layer including the last. Let $C = 2^n \sum_x p(x)^2 - 1$ be the normalized collision excess and $m = \mathbb{E}[C]$ its circuit average.

1. **Uniform Weak-Noise Concentration Milestone (Section 1, `paper/strips.tex`)**: For every fixed positive interval $[a, b]$, there exists a depth threshold $c_0 > 0$ such that for every fixed $c \ge c_0$ and relative accuracy $\varepsilon \in (0, 1)$, there exist $\eta > 0$ and $n_0$ giving an exponential concentration bound on $|C/m - 1| \ge \varepsilon$ uniformly for all even $n \ge n_0$ and all $0 \le \gamma < 1$ satisfying $a \le \gamma n L \le b$, as well as whenever $\gamma n \to 0$.
2. **Sharp $k$-Shot Self-Score Threshold (Section 2, `paper/samples.tex`)**: For $k$ independent shots drawn from a single noisy circuit, the circuit-averaged noisy self-score threshold exhibits a sharp transition at $km \to \infty$ when $\gamma n \to 0$, with two-sided failure bounds (10) above the circuit failure floor and the weak-signal limiting probability (11).
3. **Small Bounded $\gamma n$ Regime (Section 3, `paper/critical.tex`)**: Computes the exact normalized limiting mean (with critical exponents $11/6$ and $8/15$), bounds the relative variance uniformly for sufficiently small bounded $\gamma n$ (including positive limits), and extends the sampling criterion.
4. **Typical-Scale Gaussian Fluctuations (Section 4, `paper/fluctuations.tex` and `independent/BOUNDARY.md`)**: Proves a Gaussian central limit theorem at the typical fluctuation scale under the stated positive-rate lower condition, with an explicit strictly positive lower bound on the limiting variance ($\sigma^2 \ge 8/525$, strengthened via linear first-layer boundary projection in `independent/BOUNDARY.md` to $\sigma^2 \ge 77/675$).

Sections 1 and 2 stand independently of Sections 3 and 4. As documented in `REVIEW.md` and `independent/AUDIT.md`, this submission treats the weak-noise and small-bounded-$\gamma n$ regimes analytically and contains no formal Lean proof; the prior strong-noise obstruction of R. Asagiri (`#1262`, Grade B) and community review `#1273` are credited separately and not used in the proofs.

## Repository Contents

- `output/pdf/PC5543.pdf`: 23-page compiled manuscript.
- `paper/collision.tex`, `paper/strips.tex`, `paper/samples.tex`, `paper/critical.tex`, `paper/fluctuations.tex`: Authoritative LaTeX sources.
- `REVIEW.md`: Mathematical coverage summary, prior-work comparison, and referee checkpoints.
- `SHA256SUMS.txt`: Checksums for the core manuscript archive (`REVIEW.md`, `PC5543.pdf`, `check_critical.py`, and all 5 `.tex` files).
- `check_critical.py`: Python 3.10+ / NumPy finite verification script (exact recurrences at nine depths, Green function sums $4/9$ and $32/45$, critical exponents $11/6$ and $8/15$, 30 finite cut-identity checks, degree-6 score polynomial margin 12, 64 periodic transfer checks, and finite-size diagnostics).
- `independent/AUDIT.md`: Independent mathematical audit of Sections 1–4.
- `independent/BOUNDARY.md`: Linear boundary-projection strengthening of the limiting variance lower bound ($\sigma^2 \ge 77/675$).
- `independent/check_excursions.py`: Exact 4-site integer Pauli vs. trace-derived swap expansion verifier (22,269 twirl comparisons, 63,719 terminal comparisons).
- `independent/check_splits.py`: Recursive projection-splitting combinatorics verifier (12,285 blocks, 30,180 recursive terms, 5,193 multilevel survivors, 15 zero-length final markers).
- `AI_TRAJECTORY.md` and `trace/ai_trajectory.jsonl`: Sanitized AI-assisted derivation and verification trajectory.

## Reproduction

```bash
shasum -a 256 -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B check_critical.py
python3 -B independent/check_excursions.py
python3 -B independent/check_splits.py
cd paper && pdflatex -halt-on-error -interaction=nonstopmode collision.tex && pdflatex -halt-on-error -interaction=nonstopmode collision.tex
```

## License

Text and documentation are licensed under CC BY 4.0; code is licensed under Apache-2.0.
