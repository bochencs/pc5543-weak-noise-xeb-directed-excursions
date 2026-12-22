# PC-5543: Collision Statistics, Noise Phase Transition, Localization Obstructions, and Exponential Confidence in Noisy Random Quantum Circuits

This repository contains the complete four-part analytical solution, six independent mathematical audits, and 19 exact finite verification scripts for **Physics Commons PC-5543** (*Instance-wise concentration of collision probability and LXEB scores in low-noise random quantum circuits*).

## Problem & Model

Consider an even periodic ring of $n$ qubits initialized in $|0^n\rangle$ with $L = \lceil c n \rceil$ alternating nearest-neighbor layers of independent two-qubit Haar gates ($c > 0$ sufficiently large and fixed) and independent single-site depolarizing noise of rate $\gamma \in [0, 1)$ after every layer including the last. For the noisy computational-basis output distribution $q$ of a single circuit, let
$$C = 2^n \sum_x q(x)^2 - 1, \qquad m = \mathbb{E}[C],$$
and let $\widehat{C}_k$ be the average of $2^n q(x_j) - 1$ over $k$ conditionally independent draws $x_1, \dots, x_k \sim q$ from that same circuit (with $k$ chosen before the draws). Write $a = n\gamma$, $\alpha = \frac{2}{3}\log(25/16)$, $w = [(1 + 3(1-\gamma)^2)/4]^{nL}$, and $D(a) = \exp(11a/6 + 8ca^2/15)$.

## Four-Part Manuscript Suite (154 Pages Total)

1. **Core Weak-Noise & Fluctuation Manuscript ([`output/pdf/PC5543.pdf`](output/pdf/PC5543.pdf), 23 pages; sources in [`paper/`](paper/), overview in [`REVIEW.md`](REVIEW.md))**:
   - **Section 1**: Uniform exponential concentration $\mathbb{P}(|C/m - 1| \ge \varepsilon) \le e^{-\eta n}$ uniformly over bounded $\gamma n L \in [a_0, b_0]$; for positive $n\gamma \to 0$, the proved bound is $A_\varepsilon \exp[-a_\varepsilon \min(n, 1/(n\gamma))]$ (matching `paper/collision.tex` lines 50–55 and `paper/strips.tex` Eq. (2)).
   - **Section 2**: Sharp $k$-shot self-score threshold ($\mathbb{P}(\widehat{C}_k \ge (1-\delta)m) \to 1 \iff km \to \infty$ when $\gamma n \to 0$), with two-sided failure bounds and weak-signal limiting probability.
   - **Section 3**: Exact normalized limiting mean $D(a) = \exp(11a/6 + 8ca^2/15)$ (via Green sums $4/9$ and $32/45$), uniform relative variance bound, and sampling threshold for small bounded $\gamma n$.
   - **Section 4 & [`independent/BOUNDARY.md`](independent/BOUNDARY.md)**: Typical-scale Gaussian central limit theorem with explicit positive variance lower bound ($\sigma^2 \ge 8/525$, strengthened to $\sigma^2 \ge 77/675$).
2. **Complete Noise Phase Transition Supplement ([`output/pdf/PC5543-transition.pdf`](output/pdf/PC5543-transition.pdf), 69 pages; source [`supplement/transition.tex`](supplement/transition.tex), overview in [`TRANSITION.md`](TRANSITION.md))**:
   - **Subcritical ($0 \le a \le A < \alpha$)**: $m/w = D(a) + o(1)$, relative failure $\le \exp[-\Omega(\min(n, \gamma^{-1/2}))]$, and joint success $\to 1 \iff km \to \infty$.
   - **Critical Airy Window**: Locates the scale transition at $a_n^\circ = \alpha + \frac{2\Lambda}{3}n^{-2/3} - \frac{8}{9c}\frac{\log n}{n} + O(n^{-1})$ where $\Lambda \approx 1.3654443849$ is the lowest Dirichlet eigenvalue of $-\partial_x^2/4 + 3\alpha x$ on $(0, \infty)$, proves the $n^{-3/2}$ fixed-accuracy probability curve, and computes the leading calibration constant.
   - **Supercritical ($a \ge \alpha + \eta$) & Fixed Positive Noise ($\gamma \ge \gamma_0 > 0$)**: Proves $C/m$ is exponentially small outside an exponentially small exceptional set, derives the fixed-noise renewal exponent, and proves no sample count yields exponentially small failure in $n$.
3. **All-Count Localization Obstruction Addendum ([`output/pdf/PC5543-localization.pdf`](output/pdf/PC5543-localization.pdf), 21 pages; source [`localization/localization.tex`](localization/localization.tex), overview in [`LOCALIZATION-REVIEW.md`](LOCALIZATION-REVIEW.md))**:
   - Proves a uniform exponential tail for the relative squared diagonal norm above any Walsh degree, establishing for every fixed $\gamma_0 > 0$ that $P_k \le 1 - \epsilon$ uniformly over all $k \ge 1$, $\limsup P_k \le 1/2$ as $k \to \infty$, and $P_k = \mathbb{E}_U \overline{\Phi}((1-\delta)m\sqrt{k/C}) + O(k^{-a} + e^{-an})$.
   - Extends the obstruction to diminishing noise $A/n \le \gamma < 1$, proving failure probability $\ge \exp(-K/\gamma)$ at every sample count so $n\gamma \to \infty$ excludes exponential confidence.
4. **Exact Exponential Confidence & Moderate Deviations Supplement ([`output/pdf/PC5543-confidence.pdf`](output/pdf/PC5543-confidence.pdf), 41 pages; source [`deviations/confidence.tex`](deviations/confidence.tex), overview in [`CONFIDENCE.md`](CONFIDENCE.md))**:
   - Establishes the exact necessary and sufficient criterion for exponential confidence ($\mathbb{P}(\widehat{C}_k < (1-\delta)m) \le e^{-bn}$ for some $b > 0$) across the entire noise range: $\liminf_n n(A_{n,\delta} - n\gamma) > 0$ and $\liminf_n km/n > 0$ (even for gate-dependent expected budgets), and characterizes the one-sided circuit event $C < (1-\delta)m$.
   - Proves exact moderate-deviation log-probability asymptotics for both tails (through polynomial speeds $o(\sqrt{n})$ on the right tail).

Prior submission `#1262` (R. Asagiri, Grade B) and community review `#1273` establish a strong-noise obstruction separating typical and mean scores at strong noise and are credited in each manuscript. This submission provides analytical proofs and exact finite algebraic verification scripts rather than a formal Lean proof.

## Independent Audits (`independent/`)

- [`independent/AUDIT.md`](independent/AUDIT.md) & [`independent/BOUNDARY.md`](independent/BOUNDARY.md): Audit of core Sections 1–4 and strengthened boundary variance lower bound.
- [`independent/FIXED-REVIEW.md`](independent/FIXED-REVIEW.md): Independent audit of the fixed-noise separation and renewal arguments.
- [`independent/PRESSURE_AUDIT.md`](independent/PRESSURE_AUDIT.md): Independent audit of the mean pressure, subcritical estimates, and critical window.
- [`independent/SUPERCRITICAL_AUDIT.md`](independent/SUPERCRITICAL_AUDIT.md): Independent audit of the supercritical and fixed-sample estimates.
- [`independent/AIRY-AUDIT.md`](independent/AIRY-AUDIT.md): Independent audit of the Airy critical window and boundary eigenvalue asymptotics.
- [`independent/VANISHING_AUDIT.md`](independent/VANISHING_AUDIT.md): Independent audit of the diminishing-noise localization estimate.

## Reproduction

```bash
shasum -a 256 -c SHA256SUMS.txt
shasum -a 256 -c SUPPLEMENTS-SHA256.txt
for f in check_critical.py check_pressure.py check_airy.py check_constant.py          check_localization.py check_ring.py check_confidence.py check_suffix.py          independent/check_*.py; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B "$f"
done
```

## AI Trajectory

See [`AI_TRAJECTORY.md`](AI_TRAJECTORY.md) and [`trace/ai_trajectory.jsonl`](trace/ai_trajectory.jsonl) for the sanitized chronological development, audit, and verification trajectory (`GPT-6 series (xhigh)`).

## License

Text and documentation are licensed under CC BY 4.0; code is licensed under Apache-2.0.
