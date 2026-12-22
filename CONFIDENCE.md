# Exponential confidence for noisy random circuit scores

[Read the supplement](output/pdf/PC5543-confidence.pdf) or [inspect its source](deviations/confidence.tex).

This mathematical supplement provides an analytical proof independent of formal checker execution. It extends the three existing PC-5543 manuscripts included as read-only references. The original question on bounded total noise is treated by the [23-page companion](output/pdf/PC5543.pdf). The [69-page transition study](output/pdf/PC5543-transition.pdf) supplies the Airy calibration, the positive transfer and the decomposition into trajectory segments. The [21-page localization paper](output/pdf/PC5543-localization.pdf) supplies the relative degree bounds and separation at higher noise. The supplement uses local equation numbers in each part. Transition A through Transition O refer to parts of the transition study.

## What the new result decides

For an even ring of $n$ qubits with independent alternating Haar matchings at sufficiently large fixed linear depth, let $q$ be the resulting computational law after independent local depolarization at rate $\gamma\in[0,1)$ following each layer. Write $m$ for the circuit mean of $C=2^n\sum q_i^2-1$. Consider $k$ conditionally independent scores $2^n q_i-1$ from the same circuit with $i\sim q$.

For fixed $0<\delta<1$, the probability of an average below $(1-\delta)m$ is at most $\exp(-bn)$ for some $b>0$ and all sufficiently large even $n$ if and only if
\[
  \liminf n(A_{n,\delta}-n\gamma)>0,\qquad \liminf km/n>0 .
\]
Part A specifies $A_{n,\delta}$ in terms of a Dirichlet Airy eigenvalue and ground-state integrals. The count condition can use $kw/n$ in this range, with $w=[(1+3(1-\gamma)^2)/4]^{nL}$. The same criterion describes existence under an expected budget $k$ when the count can be chosen based on all gates before the draws. Stopping based on observed scores is outside the result. For the one-sided circuit event the first condition alone is necessary and sufficient.

The conditional fourth-moment estimate in Part A uses Parts B and C on a whole ring. Part C separately improves the limitation on smaller counts when $\gamma\to0$ and $n\gamma\to\infty$. Part D gives the exponential lower-tail estimate, and Part E gives matching orders for both contributions to the failure probability near the typical score. Parts F and G identify the moderate-deviation constant, including the effects of the two layers of randomness. For the right tail the exact formula is proved for speeds at most $O(n^{1/2-\epsilon})$ for each fixed $\epsilon>0$.

The fixed positive layer-noise upper tail at fixed positive relative deviation still lacks a matching rate. Small sample counts at higher noise could in principle yield success approaching one at a subexponential rate. The result in Part A excludes exponential confidence there.

## Checks

Use Python 3.10 or later with assertions enabled, a LaTeX installation and the command-line tools below. Run from the extracted archive directory.

    shasum -a 256 -c SUPPLEMENTS-SHA256.txt
    for file in check_confidence.py check_suffix.py independent/check_*.py
    do
        python3 "$file"
    done
    cd deviations
    pdflatex -halt-on-error -interaction=nonstopmode confidence.tex
    pdflatex -halt-on-error -interaction=nonstopmode confidence.tex

The checks concern conditional moments and sample signs, support covers, positive association on the cycle, prescribed boundary projections, the Green function for the first-layer tilt and the mask counts in the interval argument. They do not certify any asymptotic limit or estimate an asymptotic parameter threshold. The other three PDF source archives are unchanged.
