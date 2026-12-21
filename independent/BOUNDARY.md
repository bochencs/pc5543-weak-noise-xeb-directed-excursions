# Projection bound for the variance in FLUCTUATIONS

The two independent boundary contributions in FLUCTUATIONS (26) satisfy
\[
      \sigma_-^2\ge\frac{56}{675},\qquad
      \sigma_+^2\ge\frac{21}{675},\qquad
      \sigma^2\ge\frac{77}{675}.
\]
This strengthens the positive lower bound using only the part linearly predictable from the first gates at each end.

Work first with a fixed bound J on the times included in the boundary sums and take n large compared with J. Number the \(m_0=n/2\) first-layer pairs from the boundary under consideration. On the input side let \(R_b\) be the squared Bloch radius of one qubit in the state produced from the zero input by that pair gate. On the output side take the inverse final gate and average these squared radii over its four possible computational inputs. On each side the variables are independent between pairs, with mean \(3/5\). Write \(v\) for their variance on that side. In either case
\[
     A_1=\frac{1}{3m_0}\sum_b R_b,\qquad
     Q_b=\frac{1+R_b}{2},\qquad \mathbb E Q_b=\frac45 .
\]
The output time-zero term is constant. The input variance is \(v_-=12/175\) by the two-qubit pure-state calculation in FLUCTUATIONS §4.

For the output variance, take two distinct columns u and w of a Haar gate. Conditional on u, w is uniform in the three-dimensional complex complement with projector \(P=I-uu^*\). For \(A\) one of the three single-qubit Paulis on the chosen leg,
\[
    \mathbb E[(w^*Aw)^2\mid u]
       =\frac{(\operatorname{Tr}PA)^2+\operatorname{Tr}(PAPA)}{12}
       =\frac{2+2(u^*Au)^2}{12}.
\]
This uses \(A^2=I\) and \(\operatorname{Tr}A=0\). Thus the conditional mean squared radius is \(1/2+R(u)/6\), and distinct columns have covariance \(v_-/6\). Averaging all four columns gives \(v_+=3v_-/8\).

For \(2\le t\le J\) condition on the first gates from this boundary. Average the other \(t-1\) layers from the test Pauli towards these gates. As in CRITICAL §5, the first twirl produces \((4F_1-I)/15\), followed by \(t-2\) steps. The total coefficient of surviving intervals of length \(2l\) is
\[
              u_{t,l}=\frac4{15}(K^{t-2})_{1l},\qquad l\ge1.
\]
All remaining contributions are constants. Each surviving interval is a union of pairs of the matching opposite the conditioned gates. Therefore it cuts two distinct conditioned pairs b and c. The conditional swap expectation is \(Q_b Q_c\), since the inside full pairs and outside pairs contribute one. On the output side the uniform average over the computational word factors independently on these two pairs. The same expression results with the column-averaged radii.

Set \(\overline R=m_0^{-1}\sum_bR_b\). For every placement with distinct endpoints,
\[
   \operatorname{Cov}(Q_bQ_c,\overline R)
        =\frac{v}{m_0}\frac45
        =\frac45\operatorname{Var}(\overline R).
\]
Thus the projection coefficient of the centered boundary sum up to J onto \(\overline R-\mathbb E\overline R\) is
\[
      h_J=\frac13+\frac45\sum_{t=2}^J\sum_{l\ge1}u_{t,l}.
\]
The Green row in CRITICAL §5 gives
\[
    \sum_{t\ge2,l\ge1}u_{t,l}
       =\frac4{15}\frac{25}4\sum_{l\ge1}4^{-l}=\frac59 ,
    \qquad h_J\longrightarrow\frac79 .
\]
By Cauchy–Schwarz, n times the variance of the boundary sum is at least \(2h_J^2v\). Take the size limit first, then the time limit, justified by the absolute covariance summability of FLUCTUATIONS §3. Summing the two bounds gives
\[
           2(7/9)^2(1+3/8)(12/175)=77/675.
\]
