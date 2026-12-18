# B060. Adjacent-rank comparison of signed normal products, with an effective angular rebate

Let \(\alpha_i\ge0,\ \sum_i\alpha_i^2=1\), \(\chi=\sum_i\alpha_i^3,\ V=\sum_i\alpha_i^2(\alpha_i-\chi)^2\). For consecutive nodes \(a=1/\sqrt j,\ \ell=1/\sqrt{j+1}\), suppose \(\ell\le\chi\le a\). Write \({\rm lin}_\chi F\) for the linear interpolation of \(F(a),F(\ell)\). Set \(\psi(z)=(1+z)_+e^{-z}\), \(P_y(\tau)=\psi(y\tau)^{1/y^2}\), \(P_A(\tau)=\prod_i\psi(\alpha_i\tau)\), using the exponential Gaussian limit at \(y=0\).

1. For all \(j\ge1\) and \(\tau\ge0\), one has \(P_A(\tau)\le\exp({\rm lin}_\chi\log P_y(\tau))\). For \(j\ge8\) the same holds throughout \(\tau\ge-(1-.31/j)/a\) (in particular well into the inward interval).
2. If \(j\ge8,\ .8\le s\le1.2,\ 0\le\beta\le.38,\ C>0,\ 0\le\gamma\le 2C\), put
\[
 Y_A=\int_{\mathbb R}(C+(\gamma/2)\operatorname{sgn}t)e^{-t^2/2-\beta t}P_A(st)\,dt,
 \qquad Y_y=\text{the same weighted integral with }P_y .
\]
Then \(Y_A\le{\rm lin}_\chi Y_y-.00057\, C V\).
These compare angular distributions at the **same** radial norm s. The stationary radii and pressures of two node spheres differ; this lemma does not establish the integrated geometric inequality at a knot.

## 1. Resolvent lemma

Write \(T\) for a resolvent parameter, \(h(y)=(y-a)(y-\ell)/(1+T y)\), and \(f(x)=x h(\sqrt x)\). For \(T\ge0\) in general, or \(T\ge-(1-.31/j)/a\) for \(j\ge8\), we will prove
\[
 \sum_i \alpha_i^2 h(\alpha_i)\ge0
\]
on the common domain \(1+T\alpha_i>0\). If \(T<0\) puts a finite cutoff on an \(\alpha_i\), then it is beyond a, and approaching it from below makes f diverge to \(+\infty\). Therefore on the finite-dimensional simplex \(\sum x_i=1\) a minimum is attained away from finite cutoff boundaries, and first and second variation can be applied on its positive face. For \(x=y^2>0\), \(4y f''(x)=3h'(y)+yh''(y)\); the derivative of this last expression is \(2(1+Ta)(1+T\ell)(4+Ty)/(1+Ty)^4>0\). At \(y=\ell\) its sign is that of \((5\ell-3a)+T\ell(3\ell-a)\), positive for \(T\ge0\). In the extra inward range it is bounded below by \(-3(a-\ell)^2/a+.31\ell(3\ell-a)/(ja)>0\): for \(\rho=\ell/a\), \(3j(1-\rho)^2\le3/(4j)\), while \(.31\rho(3\rho-1)>.53\).

The common positive-face derivative admits at most two roots since \(f''\) changes sign at most once, from negative to positive. If there are two, the small value of \(\alpha\) is a singleton (opposite increments at two equal small x's would have negative second variation), and it satisfies \(v<\ell\). All equal positive coordinates give integer-node values and a nonnegative result. If there are two values, write \(v,w,\ldots,w\), with k copies of w. Only \(w\in(\ell,a)\) can contribute negatively, and then \(k=j\) because \(kw^2+v^2=1,\ 0<v<w\). Algebra using this normalization gives the required inequality as
\[
 \frac{a-v}{1+Tv}\ge \frac{w^2(\ell+v)}
             {j(a+w)(w+\ell)(1+Tw)} .
\]
The ratio of the right numerator (before \(1+Tw\)) to \(a-v\) has positive logarithmic derivative in \(v\) at \(0\le v<\ell\); a lower bound is \(4/(a+\ell)-[a/(a+\ell)+.5]/(j\ell)>0\). At \(v=\ell\) this ratio is 1. This suffices for \(T\ge0\). For \(T=-r\le0\), write the ratio as \(F\); the exact permissible upper threshold is
\[
 r\le (1-F)/(w-Fv)=1/w-\frac{v+\ell}{j(a+w)(w+\ell)-\ell v}.
\]
With \(z=v/\ell\) the first term times a is at least \(1+\ell^2 z^2/2\) and the subtracted term times a is at most \(.266(1+z)/j\), since \(j/[2j(1+\rho)-\rho]<.266\). The difference is at least \(1-.31/j\), using \(.266(1+z)-4z^2/9\le.266+9(.266)^2/16<.31\). This proves the lemma.

The difference between \((1+T y)^{-1}\) and its line at the two nodes is \(T^2(y-a)(y-\ell)/[(1+Ta)(1+T\ell)(1+Ty)]\). Apply the lemma to this difference under weights \(\alpha_i^2\); then integrate with \(T=\tau r\), \(0\le r\le1\), using
\[
 \log\psi(\tau y)/y^2=-\tau^2\int_0^1\frac{r\,dr}{1+\tau r y}.
\]
True spectrum cutoffs simply put \(P_A=0\), while the node factors stay positive in the stated inward range. This proves item 1 without a curvature or graph enumeration.

## 2. Tail charge and strict outward gain

In the remaining inward region put \(z=|\tau|\), \(u=z y,\ w=1-u\) on the positive-density domain. For \(y\in[\ell,a]\), \(w\le w_c:=1-(1-.31/j)\ell/a\). Jensen gives \(P_A(-z)\le P_\chi(-z)\), including spectrum cutoffs. A bound for the lower second derivative of \(P_y(-z)\) follows directly from the potential: if \(L=\log P_y(-z)\), then \(L_y=y^{-3}A(u)\) with \(A=-2\log(1-u)-2u-u^2/(1-u)\le0\) and \(A'=-u^2/(1-u)^2\). Therefore \(P_{yy}\ge P L_{yy}\ge-P y^{-4}u^3/w^2\). This extends through the cutoff since \(1/y^2\ge j\ge8\). The absolute debit on the negative second derivative is bounded by
\[
 M_j=(j+1)^2 w_c^{j-2}e^{j(1-w_c)} .
\]
Indeed \(w e^{1-w}<1\), and \(w^{j-2}e^{j(1-w)}\) is increasing for \(w\le w_c\). Thus the interpolation may lose at most \(\tfrac12 M_j(a-\chi)(\chi-\ell)\). R155 bounds the last product by \(\chi^2 V\le V/j\). At \(j=8\), \(w_c<.09374\) gives \(M_8<.078\). At \(j\ge9,\ w_c\le.81/j\) and the resulting upper bound \((j+1)^2(.81/j)^{j-2}e^{j-.81}\) decreases (its successive ratio is bounded by \(((j+2)/(j+1))^2 .81e/(j+1)<1\)). Its value at nine is \(<.018\). For \(.8\le s\le1.2\), the inward tail starts at \(|t|\ge(\sqrt8-.31/\sqrt8)/1.2>2.26568\). Mills' bound gives \(\int_{2.26568}^{\infty}e^{-t^2/2+.38t}\,dt<.097\). Since its signed weight is at most C, the **total** debit is at most \(.078\cdot.097\cdot C V/16<.000473 C V\).

For the outward gain, use R136.3 in its log form, so the Jensen gain over \(\log P_\chi(\tau)\) is at least \(\tau^4 V/(4D)\), \(D=(1+.8\tau\chi)^2(1+.8\tau\max\alpha_i)\). The log interpolation loss from \(\chi\) to the two nodes costs at most \(\tau^4(a-\chi)(\chi-\ell)/4\), since \((\log P_y)_{yy}\ge-\tau^4/2\) on \(\tau\ge0\). Thus the log gain over the node geometric mean is at least \(d V\) for \(d=\tau^4(1/D-1/j)/4\), on the intervals below. We have \(\chi<.354,\ \max\alpha_i<.708,\ V\le \chi^{4/3}-\chi^2\le1/8\). The geometric mean is at least \(e^{-\tau^2/2}\) on \(\tau\ge0\). Hence on a block \(u\le t\le v\) the integrated outward gain is bounded below by \(C V\) times
\[
 \frac{(v-u)(.8u)^4(1/D_v-.125)}{4[1+(1.2v)^4/32]}\, e^{-1.22 v^2-.38v},
 \qquad
 D_v=(1+.8(1.2v)\cdot.354)^2(1+.8(1.2v)\cdot.708).
\]
Use the signed weight \(\ge C\) and \(1-e^{-dV}\ge dV/(1+dV)\). On \([.5,.7],[.7,.9],[.9,1.1],[1.1,1.3]\) the displayed quantities exceed .000168, .000297, .000328 and .000255, respectively. On the rest of the comparable domain item 1 guarantees nonnegative gain. This totals \(>.001048 C V\), which after the stated tail debit gives \(>.00057 C V\). The endpoint \(V=0\) follows by direct equality. The directed scalar checks can be reproduced by the positive exponential series with an upper geometric tail; no geometric-search step is used.

**Check status.** Rank independently cold-read the simplex resolvent argument and obtained the exact inward threshold identity; the coordinator verified the .31/j strengthening and independently ran the directed arithmetic below. The finite-pressure angular comparison does not supply the variable-s radial price, gradient repayment, or proof of a full knot value.

## 3. Extension to every radial norm

Under \(j\ge8,\ 0\le\beta\le.38,\ 0\le\gamma\le2C\), for all \(s>0\) the same proof in fact gives
\[
 {\rm lin}_\chi Y_y-Y_A\ \ge\ CV
   \begin{cases}
      .00232\,s^4,&s\le1.2,\\
      .00419/s,&s\ge1.2 .
   \end{cases}
\]
Either bound is valid at 1.2 (take the stronger there if desired). This improves the central stated reserve; it does not handle \(\chi>1/\sqrt8\).

For \(s\le1.2\), keep \(t\) in the four blocks of §2 and use \(st\ge s u\) instead of \(.8u\). Thus the outward gain is \(>.001048(s/.8)^4 C V\). For the inward tail put \(\lambda=1.2/s\ge1,\ t_0=2.26568\). The same Mills upper bound at \(\lambda t_0\) is at most \(\lambda^{-4}\) times its value at \(t_0\): the ratio of denominators is at most \(\lambda^{-1}\), and the exponential ratio has upper bound \(e^{-(\lambda-1)(t_0^2-.38t_0)}\le\lambda^{-3}\) since \(t_0^2-.38t_0>3\). Hence the tail charge is at most \(.000473(s/1.2)^4 C V\), proving the first bound.

For \(s\ge1.2\), use the variable \(\tau=st\) on the four blocks \([.6,.9],[.9,1.2],[1.2,1.5],[1.5,1.8]\) and \(\exp[-(1+1/1.44)\tau^2/2-.38\tau/1.2]\) in the outward gain. The corresponding four positive integrals, bounded by their same endpoint formulas as in §2, exceed \(.001065,\ .001927,\ .001753,\ .000957\), times \(CV/s\). On the inward side the tail is supported in \(|\tau|\in[(1-.31/j)/a,1/\ell]\) since \(P_\chi\) vanishes beyond the latter endpoint. This interval has length \(\sqrt{j+1}-\sqrt j+.31/\sqrt j<.81/\sqrt j\). Use \(e^{-t^2/2+\beta|t|}\le e^{.38^2/2}\) and the same \(.078/(2j)\) debit to get \(<.001501 CV/s\). Subtract from the four positive terms to get the claimed \(.00419/s\) margin. All exponential numerical inequalities are directed via the included exact series check.


**Sharpening after T137.** The checked primal part of T137 proves the arithmetic interpolation inequality on the *entire* inward half-line, for every rank interval, and exact node comparison. Its proof is distinct from the partial geometric interpolation proved here. Thus for the restricted angular-gain hypotheses of §§2–3 the inward debit may now be omitted: the gain improves to \(.001048(s/.8)^4 CV\) for \(s\le1.2\) and \(.005702 CV/s\) for \(s\ge1.2\). These are strict positive rebates at finite pressure inside an otherwise exact angular interpolation. A radial and curvature budget, not the inward focal cutoff, is the remaining difficulty at this step.
