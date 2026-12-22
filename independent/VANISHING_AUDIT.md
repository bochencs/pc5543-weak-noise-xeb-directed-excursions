# PC-005543. Review of the diminishing-noise estimate

I read VANISHING.md (10,373 bytes), the localized norm and sampling arguments in LOCALIZATION.md, the final count comparison in FIXED.md, and (1) in SUPERCRITICAL.md. I find no mathematical obstruction to (V1). My check is analytic. The accompanying finite support tests do not prove an asymptotic estimate. Section 2 below shows why an attempt to improve (V1) using only a final random portion of the circuit needs extra information.

## 1. Constants and conditioning

For a fixed history of extremal occupied sites, each strictly interior pair before an update sees an independent uniform Pauli on each wire. Uniformity persists because the undamped transition fixes the identity and randomizes the nonidentity part uniformly. At a boundary that outputs the outer site, the other site is an independent uniform Pauli once the outer site is known to be occupied. When the endpoints belong to the same pair the next interior is empty. Future extrema have transition probabilities depending only on the two current extrema. Thus conditioning on the full extremal history preserves the claimed product law on each slice separately. This argument uses the undamped chain.

In (V2) the last \(\lfloor j/4\rfloor+1\) slices all have positive indices since \(j\le B+1\) and \(B\ge1\). Each has at least \(3j/2-4\) interior sites. The linear coefficient of the logarithm of the displayed Markov bound is
\[
  0.06+\tfrac32\log((1+3e^{-6})/4)<-2.
\]
This pays for \(4^j\) and the union over slices without independence in time. The remaining sum costs \(\exp[O(1/\gamma)]\). The strict inequality \((16/25)^2/(1-10^{-4})^2<0.409850\) permits a fixed large block constant before choosing the size threshold \(A\).

For (V3), if a positive coefficient has span one, a prescribed singleton projection has nonzero length almost surely by its inverse moment. This inductively ensures \(U_i(1)>0\). Simultaneous reductions of different groups do not interfere because their outputs have different active sets in the matching just applied. The inward choices reduce the span even when the extremal centers meet in the next matching. Conditioning on intermediate layers in reverse order costs \(K^R t^{-O(R^2)}\), whose logarithm is \(O(1/\gamma)\).

For (V5), let \(b_0=\log3\) and \(b_i=-\log t\) for \(1\le i\le D\). In Hölder take exponents \((\sum_j b_j)/b_i\). Each powered factor has expectation \(4^{-n}(1+t^D)^n\) under its uniform Pauli marginal. This proof does not assume independence between times. The no-visit estimate discards restrictions strictly before the cut while retaining a noncompact starting support for the remaining segment. The final geometric sum has ratio \((b_+/b_-)^z<1\) independent of \(\gamma\). In fact the same proof bounds the squared relative mass on supports not contained in any cyclic arc of \(M\) sites. A compact starting arc spreads by at most two sites per step, which was the only use of the degree cutoff.

The order of constants in the sampling comparison is valid. First fix the separation rate for \(n\gamma\ge \alpha_c+1\). The projection estimate, including its exponent constant in the failure lower bound, is uniform once \(A\) exceeds the geometric and initial segment thresholds. Then enlarge \(A\) to absorb the change of sampling law with room in the exponent. The zero-noise endpoint is outside these hypotheses.

## 2. A limit on arguments using just the last random layers

This is a counterexample to a stronger auxiliary assertion for arbitrary input states of the final layers. The initial condition of PC-005543 is essential. The following construction changes the earlier part of the experiment and does not refute a claim about its prescribed pure input.

Take \(\gamma\to0\) and \(n\gamma\to\infty\). Set \(W=\lfloor1/\gamma\rfloor\), \(t=(1-\gamma)^2\), and \(1\le d\le\frac12\log W\), using natural logarithms. Use the prescribed last \(d\) random layers with their depolarization. One can choose an independent random input density matrix for these layers with all the following properties for any prescribed \(m_0\in(0,e^{-\beta n}]\) at fixed \(\beta>0\).

* The mean collision statistic is exactly \(m_0\), and \(\mathbb E\sqrt{C/m_0}\le e^{-\Omega(n)}\).
* All nonconstant Walsh coefficients are supported in one arc of length at most \(W+2d\).
* For some absolute \(a>0\), uniformly for
\[
                1\le k\le \exp\{aW(2t/5)^d/d\},
\]
the sample mean exceeds \((1-\delta)m_0\) with probability tending to one for every \(0<\delta<1\). The exponent in this count range tends to infinity.

Thus localization on the scale \(1/\gamma\), even with exact support containment and exponential square-root separation, cannot by itself give a constant lower bound on failure using those final random layers.

Let \(\sigma\) be the product with each site of a specified \(W\)-site arc in \(|0\rangle\) and every other site maximally mixed. Let \(p\) be its random output law after these layers and \(g(y)=2^np(y)\). Set \(M=\mathbb E_U\mathbb E_{\rm unif}(g-1)^2\). We first show
\[
       (2t/5)^d/3\le M\le 2^W,\qquad
       \mathbb E_U\mathbb E_{\rm unif}\sqrt{g}
                    \le \exp\{-bW(2t/5)^d/d\}                   \tag{A}
\]
for some absolute \(b>0\). The upper bound on \(M\) follows by contraction of the squared Pauli norm. Choose at least \(W/(8d)\) sites with backwards cones disjoint and entirely inside the arc. This is possible for all sufficiently large \(W\) by using spacing \(2d+2\) and trimming \(d\) sites from each end. Conditional on the gates, the output restricted to these sites is a product law, since the cones are disjoint and the input is a product. Their biases \(v_i=\mathbb E_p(-1)^{y_i}\) are independent over the random gates.

For each such site the squared Haar transition backwards from its \(Z\) test can be restricted to singleton paths throughout. Each step costs \(2t/5\), and the initial axis is \(Z\) with conditional probability \(1/3\). The whole cone is in the pure portion, giving \(\mathbb E v_i^2\ge(2t/5)^d/3\). All other terms in this second moment are nonnegative by the Haar signs. This proves the lower bound on \(M\). Marginalization increases the affinity to the uniform law by Cauchy–Schwarz. For a single-site bias \(v\), that affinity is bounded by
\[
       \frac{\sqrt{1+v}+\sqrt{1-v}}2
              =\sqrt{\frac{1+\sqrt{1-v^2}}2}\le 1-v^2/8 .
\]
Taking the product of expectations proves (A), for instance with \(b=1/192\).

Write \(\omega=I/2^n\) and \(\epsilon=2m_0\). With probability \(1-\pi\) take the input
\[
            \rho=(1+\epsilon)\omega-\epsilon\sigma,
\]
and with probability \(\pi\) take \(\sigma\), where
\[
             \pi=\frac{m_0/M-\epsilon^2}{1-\epsilon^2}.
\]
Since \(W=o(n)\), \(\epsilon(2^W-1)\le1\) for large \(n\), so \(\rho\) is a density matrix. Equation (A) implies \(\epsilon^2<m_0/M<1\), so \(\pi\in(0,1)\) and \(\pi\le2m_0/M\). The last layers are unital. Their score on the common branch is \(\epsilon(1-g)\) and on the rare branch it is \(g-1\). This gives mean collision \(m_0\), and by Jensen
\[
    \mathbb E\sqrt{C/m_0}
          \le (\epsilon+\pi)\sqrt{M/m_0}
          \le 2\sqrt{m_0M}+2\sqrt{m_0/M}=e^{-\Omega(n)} .
\]
Both branches have the claimed support property by finite propagation. One can randomize the initial arc by an independent translation by two-site increments while preserving the conclusions.

On the common branch the actual density relative to uniform is at most \(1+\epsilon\). For one actual draw the probability of \(g>1/2\) is at most \((1+\epsilon)\sqrt{2}\) times the affinity in (A), after averaging the gates. A union bound over the \(k\) draws, which need not use independent circuits, still tends to zero for \(a=b/2\). Otherwise every score is at least \(m_0\). The rare branch has vanishing probability. The divergence \(W(2t/5)^d/d\to\infty\) holds even at the longest allowed depth, which completes this comparison.
