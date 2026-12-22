# Collision statistics under local noise in random quantum circuits

[Read the 23-page manuscript](output/pdf/PC5543.pdf). Mathematical review copy for Physics Commons PC-5543, 21 December 2026 UTC.

## Coverage

Use independent Haar two-qubit gates on the alternating periodic even chain, initial computational zero state, and independent local depolarization after every layer, including the last. The depth L is the ceiling of cn for a sufficiently large fixed c. The statistic is the computational collision probability of the noisy mixed state, multiplied by 2ⁿ with one subtracted. Write m for its circuit average.

* Section 1 proves the concentration milestone on paper. For every fixed positive interval [a,b], choose a depth threshold. Every larger fixed depth coefficient and every fixed relative accuracy in (0,1) give a positive exponential rate and a size threshold, uniform for even n above that threshold and all 0 ≤ γ < 1 satisfying a ≤ γnL ≤ b. The mean is positive by (1). The prefactor in (2) can be absorbed by reducing the exponential rate. This also proves concentration when γn tends to zero.
* Section 2 considers k shots from one circuit. The event concerns the average of its own noisy score evaluated on those shots. For γn tending to zero, success tends to one exactly when km tends to infinity. Equation (10) gives two-sided failure estimates in the confidence range covered by (10) (the second upper-bound term reflects exceptional circuits rather than a nonzero lower floor on failure). Equation (11) gives the limiting probability for weak signals.
* Section 3 treats sufficiently small bounded γn, including a positive limit. It computes the normalized limiting mean, bounds the relative variance and extends the sampling criterion.
* Section 4 proves a Gaussian limit at the typical fluctuation scale under the stated positive-rate lower condition. Its variance has an explicit strictly positive lower bound. It does not identify a sharp fixed-deviation exponent.

Sections 1 and 2 stand independently of Sections 3 and 4. The threshold constants are existential. This review copy contains no Lean proof or formal checker result. The intermediate and larger noise range is not classified here.

## Prior work and limitations of comparison

The public listing credits R. Asagiri [#1262](https://github.com/OpenRSI-Foundation/physics-commons/issues/1262) with a strong-noise obstruction. [Review #1273](https://github.com/OpenRSI-Foundation/physics-commons/issues/1273) analyzes that obstruction and extends it to joint sampling at very strong noise. The accessible record used here was the problem listing, discussion and review. The original issue body and linked author report were unavailable at the time of checking. This comparison makes no comprehensive priority claim. Neither strong-noise result is used in the proofs. The manuscript cites the ideal-circuit and noisy average estimates that motivate the question.

## Points for mathematical review

1. Check that a cut replacing the final empty strip is permitted in the alternating expansion, and that a return crossing a globally replaced strip is bounded by the dimension term before imposing light-cone constraints. The constants in the proof of (2) must be chosen before the occupied layers and their sites.
2. Check the two different laws in Section 2. The score has uniform mean zero and mean C under its own noisy law. For the converse at small m, the auxiliary conditioned law is used only to show a strictly subtarget average with fixed positive probability, before changing measure.
3. Check (16) and (20) with both histories conditioned on the relative labels. The cut comparison uses fourth-order twirls. In Section 3.6 the expansion over clean strips must factor the quartet without imposing any constraints on the unselected strips.
4. In Section 4 the exponentially weighted centered truncation is needed even as γn tends to zero. For fixed truncation size the bulk pairs have smaller fluctuations than the boundary labels. The limit first takes n large, then removes the truncation.

## Reproduction

Use Python 3.10 or later with NumPy and assertions enabled. The manuscript uses pdfLaTeX with standard AMS, Latin Modern, microtype, booktabs, titlesec, fancyhdr and hyperref packages. Run from the extracted PC5543-review directory.

    shasum -a 256 -c SHA256SUMS.txt
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 check_critical.py
    cd paper
    pdflatex -halt-on-error -interaction=nonstopmode collision.tex
    pdflatex -halt-on-error -interaction=nonstopmode collision.tex

The finite checks compare two recurrences at nine depths, the Green sums, the score polynomial, the cut identities in 30 finite cases and periodic transfers in 64 settings. Additional finite-size diagnostics use an illustrative depth factor of five. The diagnostics do not certify the asymptotic thresholds. The five source files in paper are authoritative for this version.
