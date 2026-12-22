# Noisy output scores in random quantum circuits

[Read the 21-page addendum](output/pdf/PC5543-localization.pdf) or inspect the [self-contained TeX](localization/localization.tex).

This mathematical addendum concerns the sampling extension of Physics Commons PC-5543. It leaves the separate 23-page treatment of the original noise window and the 69-page transition supplement unchanged. The results assume even periodic chains at depth $L=\lceil cn\rceil$ for fixed $c>0$ and the noisy self-score specified on page 1. The count is fixed in advance. A relative accuracy $0<\delta<1$ is fixed throughout.

* At every strictly positive fixed noise lower bound, every count has failure probability bounded below by a positive constant for all sufficiently large even system sizes. For counts tending to infinity, success has upper limit at most one half. Equation (1) gives a uniform normal approximation with error decreasing polynomially in the sample count plus a term exponentially small in the system size.
* In the larger range $A/n\le\gamma<1$ with $A$ sufficiently large, Appendix B gives a failure lower bound of $\exp(-K/\gamma)$. Hence $n\gamma\to\infty$ excludes exponentially high confidence at any sample count. This estimate still allows the failure probability to tend to zero slowly at diminishing noise. The normal approximation in (V1) is useful once the count is large on the scale $\exp(K'/\gamma)$.
* Equation (9) and its extension (V1) control the fraction of the **actual** diagonal norm lying above a specified Walsh degree, including circuits whose full score is very small.

## Proof dependencies

Sections 1–5 supply the new fixed-noise argument. Appendix A reproduces the required fixed-noise separation argument from Part E of the transition supplement, which builds on the singleton strategy in Physics Commons #1262 and review #1273. Appendix B extends the argument to diminishing noise. Its last paragraph uses Appendix D. Appendix D uses only the first three subsections of B, the line contraction in C adapted from Part F, and the fixed-noise bound in A. It avoids dependence on the remainder of the transition supplement. The constant $A$ in this direct approach need not be close to the critical threshold.

The archive includes the complete stand-alone TeX source and finite tests. This is an analytical proof without Lean verification. Finite tests complement the proof and do not establish its asymptotic claims.

## Reproduction

Run these commands from the extracted directory with Python 3.11 or later, assertions enabled, and a standard LaTeX installation.

    shasum -a 256 -c SUPPLEMENTS-SHA256.txt
    python3 check_localization.py
    python3 check_ring.py
    python3 independent/check_span.py
    python3 independent/check_vanishing.py
    cd localization
    pdflatex -halt-on-error -interaction=nonstopmode localization.tex
    pdflatex -halt-on-error -interaction=nonstopmode localization.tex

The rational certificate checks each 25th root from below by integer powering. The other checks cover the independent span comparison, exact extremal histories and initial damping, half-line reflection, lifted intervals and first/last projections of signed products.
