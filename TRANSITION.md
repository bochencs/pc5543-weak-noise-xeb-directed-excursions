# The noise transition of collision statistics in random quantum circuits

[69-page supplement](output/pdf/PC5543-transition.pdf) · [Companion manuscript](output/pdf/PC5543.pdf) · [Supplement source](supplement/transition.tex)

21 December 2026 UTC. This mathematical supplement extends the 23-page companion for Physics Commons PC-5543. Its original source and archive remain unchanged. All limits below use an even periodic chain and independent Haar two-qubit gates in alternating matchings, initial computational zero state, depth $L=\lceil cn\rceil$ and independent single-site depolarization with $0\le\gamma<1$ after every layer. Take c sufficiently large and fixed for all combined statements.

## Main results

Write $a=n\gamma$, $\alpha=(2/3)\log(25/16)$, $r=16/25$, $w=[1-3(2\gamma-\gamma^2)/4]^{nL}$ and $D(a)=\exp(11a/6+8ca^2/15)$. For the noisy output law q put $C=2^n\sum_i q_i^2-1$ and $m=\mathbb E C>0$. For fixed $0<\delta<1$, joint success means that the mean of $2^n q_i-1$ on k independent samples from that same q is at least $(1-\delta)m$.

| Noise range | Collision | Joint success |
| --- | --- | --- |
| $0\le a\le A<\alpha$ | $m/w=D(a)+o(1)$ and relative failure at most $\exp[-\Omega(\min(n,\gamma^{-1/2}))]$ | Tends to one exactly when $km\to\infty$ |
| $a$ in a fixed neighborhood of $\alpha$ | $C/w$ is typically near $D(a)$, including when $m/w$ is much larger | Exact high-probability criterion in Part G (3) for every sequence of sample counts |
| $a\ge\alpha+\eta$ for fixed $\eta>0$ | $C/m$ is exponentially small outside an exponentially small exceptional set | Success is exponentially small whenever $km$ stays bounded below |
| $\gamma\ge\gamma_0>0$ | Same separation, with a renewal formula for the mean exponent at fixed noise | No count achieves failure exponentially small in n. Part P gives additional all-count obstructions with explicit quantifiers |

Part A computes the exponential rate of m for $\gamma\to0$, including $n\gamma\to\infty$. Parts H through O locate the change of scale at
\[
 a_n^\circ=\alpha+\frac{2\Lambda}{3}n^{-2/3}
                   -\frac{8}{9c}\frac{\log n}{n},
\]
up to order $1/n$. Here $\Lambda$ is the lowest Dirichlet eigenvalue of $-\partial_x^2/4+3\alpha x$ on the positive half-line. Part L gives the $n^{-3/2}$ fixed-accuracy probability curve using one deterministic calibration $m(a_n^\circ)$. Part O supplies the leading calibration constant. That asymptotic alone has less precision than the finer probability curve requires.

## Dependencies and review priorities

The supplement uses the companion for the global Haar comparison, trajectory expansion, small-noise estimates and the variance of the boundary fluctuations. Each letter in the supplement denotes one part with its own local equation numbers.

* Parts A–D prove the pressure, subcritical estimates and the first boundary extension. Part B supplies the spatial decomposition used in C. The notation for the scalar test of a pair of Pauli histories is in companion Section 3.
* Parts E–G treat fixed positive noise, contraction on a line and analytic continuation for typical circuits. Part P uses E for a separate converse when k is small.
* Parts H–K bound the competing sparse contribution using an interval evolution with first hits from words having several intervals. Part J proves the terminal smoothing bound. Part L uses K together with estimates for the other side of the cut.
* Parts M and N give the initial interval density and the third-order eigenvalue correction. Part O combines them with a finite-time spectral limit. In reviewing O pay particular attention to (8)–(10), the order of the limits and the short-time sum in Section 5. These last steps are newer than the first independent reading of L.

Earlier work credited in the problem listing is discussed on page 2 and in the companion. The earlier issue body and linked author report were unavailable in the last source check. No claim of exhaustive priority or of formal machine verification is made. The general high-probability question for $km\to0$ well above the transition remains open, as do matching lower bounds for fixed relative deviations below the transition. This supplement accompanies the 23-page main manuscript.

## Local reproduction

The supplement compiles independently as a TeX file. For the mathematics, read it together with the companion. The companion archive contains the five original TeX files. The new finite checks need only Python 3.10 or later with assertions enabled. From the unpacked top-level review directory run

    shasum -a 256 -c SUPPLEMENTS-SHA256.txt
    for file in check_pressure.py check_airy.py check_constant.py independent/check_*.py
    do
        python3 "$file"
    done
    cd supplement
    pdflatex -halt-on-error -interaction=nonstopmode transition.tex
    pdflatex -halt-on-error -interaction=nonstopmode transition.tex

The finite checks compare positive Pauli and swap transfers, support and spatial recursions, the one-hole harmonic identity, adjacent-wall counts, the Airy eigenvalue and overlap by independent numerical methods, and the sign and size of the calibration term with depth rounding. They do not replace the limiting arguments. The exact command-line environment and printed output can vary by host.
