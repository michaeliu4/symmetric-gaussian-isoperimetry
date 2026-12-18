# G157. Differentiating the real-angle matched slope instead of differencing its errors

Assume R179's T133 pair at \(.065\le b\le.10\). At **every real** \(x\in[.10,.165]\), write \(S^2+bxS=1,\ u=1/S,\ \xi=xS,\ Z=Y_x(S),\ d(x)=-4Y_x'(S)/(2S+bx)\) as in R161. Here the prime in \(Y_x'\) is radial. We claim the ordinary angular derivative at fixed \(b,C,\gamma\) satisfies
\[
                         .0154 < d'(x) < .042 .                      \tag{157.1}
\]
This is a derivative estimate, not a comparison by itself.

## 1. A two-scale height estimate

Write \(\mathsf Y,\mathsf D\) for the total and exterior T131 integrals in \(\xi\), so \(Z=(C-\gamma/2)\mathsf Y+\gamma\mathsf D\). By R180 and R179,
\[
 .9977<1-x^2/12\le Z\le1,\quad
 .999b\le\gamma\le1.001b,\quad |bZ-\gamma|<.000313,
 \qquad 1-bx\le\xi'\le1,\qquad .991x\le\xi\le x .
\]
Here \(x\ge.10\) places it at or beyond the upper active node, the height comparison is the one in R180 §1/R181, and \(1.76<\mathsf Y<1.78\) follows from the corresponding log bounds in T131 (at the node \(1/\mathsf Y\) is the chi density at radius \(u/x\), within .051 of its mode).

We need
\[
 \begin{array}{c|c|c}
 x& Z'\ge&Z'\le\\\hline
 [.10,.13]&-.1625x+.1225b&-.14x+.17b\\
 [.13,.165]&-.1637x+.115b&-.14x+.17b .
 \end{array}
\]
Indeed R180 §1 with \(h=.165\) gives
\(-\mathsf Y''/\sqrt\pi>.164,\ \mathsf Y'(0)/\sqrt\pi\le b^3/12\),
\(\partial_\xi\log\mathsf Y\ge-\xi/[6(1-b\xi)^2]\), and \(\mathsf D'\le1/6\). These imply the upper estimates and the two lower x coefficients, using \(C-\gamma/2\le .566-.499\cdot.065\) in the latter. For the lower b coefficients, write
\[
 \mathsf D=\int_0^\infty
 e^{-bt-t^2/2-(1-b\xi)\int_0^t r/(1+\xi r)\,dr}\,dt.
\]
Differentiate in \(\xi\), bound the exponential below by \(e^{-bt-t^2}\), and apply Jensen to each rational kernel first with weights \(r\,dr,\ r^2dr\) on \([0,t]\), then to the product of the exponential and denominator under normalized \(t^2e^{-t^2}dt,\ t^3e^{-t^2}dt\), respectively. At \(x\le h\) this gives
\[
 \mathsf D'\ge \frac{.22155\cdot .065\, e^{-.1129}}{1+.753h}
      +\frac{(1-.10h)e^{-.133}}{6(1+.998h)^2}.
\]
Multiply by \(.999 b(1-.10h)\) for \(h=.13,.165\); even the cubic Taylor lower bounds for the exponentials suffice. In particular \(|Z'|<.021\).

## 2. Keeping moving-threshold errors differentiable

Use R161's variables \(W=x\chi_{1+x^{-2}},\ \rho=\rho_W,\ \epsilon=x^2\), and rational recurrence \(T_i\) through \(i=5\). Let \(g=T_5'\), \(\|g\|_\infty\le5\) by the binomial numerator bound (largest absolute numerator/denominator coefficient ratio \(112361/24576\)). Set
\[
 M=E g(W),\qquad Q=\operatorname{Cov}(g(W),{\bf1}_{W>u})/\rho(u).
\]
Then
\[
                 |M|\le 5,\quad |M'|\le12.25/x,\quad
                 |Q|\le5x,\quad |Q'|\le60 .
\]

Here are details for the prime on the law of W. Its density is proportional to \(e^{-(w^2-1-2\log w)/(2x^2)}\) on a fixed half-line. Its score is the centered statistic \(L(w)=w^2-1-2\log w\), divided by \(x^3\). With \(j=(1+x^{-2})/2\), \(W^2/(2x^2)\) has the unit-rate gamma law of shape j; thus
\[
 0\le EL=x^2-\log(2x^2)-\psi(j)\le 2x^2,\qquad
 \operatorname{Var} L=4x^4j+\psi'(j)-4x^2\le6x^4 .
\]
Indeed \(\psi(j)\ge\log j-1/j\) by Jensen on the reciprocal at \(j+1\), and \(\log(1+x^2)\ge x^2/(1+x^2)\). Also \(\psi'(j)=\sum_{i\ge0}(j+i)^{-2}\le j^{-2}+j^{-1}\) by gamma recursion; the remainder vanishes since \(\psi'(v)\) is the variance of \(\log(G_v/v)\) for a shape-v gamma variable, bounded by the second moments about one of \(G_v/v\) and \(v/G_v\), both tending to zero. The covariance of a gamma variable with its log equals one by the same recursion.

Thus the score has norm at most \(\sqrt6/x\), proving the M assertions. The centered indicator has norm at most \(1/2\) and \(\rho(u)\ge.5/x\) by §1, proving the Q size bound. Since \(u\le1.009,\ u-1\le.505bx,\ 0\le u'\le.0505\), we have \(L(u)\le2(u-1)^2\) and
\[
 |(\log\rho(u))'|\le 2/x+(u-1/u)u'/x^2\le2.01/x .
\]
The covariance derivative at fixed cutoff has absolute value at most \(10\sqrt6/x\) by the score bound applied to the product of the two centered factors; the moving cutoff adds at most \(10u'\rho(u)\). Division and the quotient rule give \(20\sqrt6+.505+5\cdot2.01<60\). Differentiation under the integrals follows from the displayed exponentially decaying density with positive powers at zero, locally uniformly in x.

## 3. Real-angle recurrence

In R161 notation put \(D=D_1\), and
\[
 A=D_0+4u[-21 x^6/2048+399 x^8/8192].
\]
Applying (161.1) with the **exact** remainders at order five, including \(T_4'(1)=399/8192\), gives
\[
 d=ZA+(bZ-\gamma)D
 +4u\gamma[x^5T_3(u)+x^7T_4(u)]
 +4u[Zx^{10} M+\gamma x^9 Q].
\]
In the last term the two powers differ because the Stein-kernel covariance is divided by x in (161.1).

For clarity the bounds used upon differentiation are
\[
 .9999\le A\le1.004,\qquad .2485x-.634x^3\le A'\le .259x,\qquad
 0\le D\le.52(x+b),\quad |D'|\le.54 .
\]
Indeed \(4u/(1+u)^2\) has derivative between \(-.00128x\) and zero. The terms \(ux^2/8-5ux^4/32\) have derivative between \(.25x-.633x^3\) and \(.25225+.001042\) times x on the upper side. The next negative \(x^6\) term costs at most \(.00019x\); the \(x^8\) term and \(4ub x^3T_2(u)\) have nonnegative derivatives summing to less than \(.0035x\). For these and D one may directly use \(0<T_2<.016,\ T_2>.014,\ |T_2'|<.05,\ |T_1|\le.125,\ |T_1'|\le.033\) on \([1,1.009]\), and \(u^2/[(u+1)^2(1+u^2)]\le1/8\) with derivative of size below .01. The two remaining derivatives of the terms with \(4u\) have absolute values below .000094 and .000027: use \(|T_3|\le.05,\ |T_4|\le.25,\ |T_3'|\le1.25,\ |T_4'|\le2.5\) and §2. Explicit upper estimates are
\[
 4.036\cdot.101x^4[5.01\cdot.05+.0505\cdot1.25 x+7.01\cdot.25x^2+.0505\cdot2.5x^3],
\quad
 4.036x^9[5\cdot10.02+12.25+.101(9.01\cdot5+60)].
\]
Therefore
\[
        |d'-(A+bD)Z'-ZA'|<.00031 .
\]
The upper bound of (157.1) follows immediately, using \(A+bD\in[.9999,1.018]\). For the lower bound use \(Z'\ge -p x+q b\) from either row of §1, so
\[
 d'\ge 1.018(-p x+.065 q)+.9977(.2485x-.634x^3)-.00031.
\]
This concave expression has minimum at an endpoint on each row, respectively \(>.01541,\ >.01647\). This establishes (157.1) without extrapolating an integer-angle spacing error to arbitrarily short intervals.