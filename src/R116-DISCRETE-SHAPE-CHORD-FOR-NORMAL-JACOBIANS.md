# R116. Discrete adjacent-rank compression of the signed normal Jacobian

## R116. The discrete shape chord: a sharp compression of both normal Jacobians

The following is algebraic, with no dimensional asymptotic, pressure hypothesis or computer-assisted sign check. In V43 notation put \(\psi(y)=(1+y)_+e^{-y}\). For nonnegative numbers \(a_i\) with \(\sum_{i=1}^d a_i^2=1\), let
\[
 x=\sum_i a_i^3,\qquad l_j=j^{-1/2},\qquad
 D_{j}(t)=\psi(t/\sqrt j)^j .
\]
Then \(l_d\le x\le l_1\). At every real t, the product satisfies the **adjacent integer-rank comparison**
\[
 \prod_i\psi(t a_i)\ \le\
 \frac{x-l_{m+1}}{l_m-l_{m+1}}D_m(t)
 +\frac{l_m-x}{l_m-l_{m+1}}D_{m+1}(t)
 \qquad(l_{m+1}\le x\le l_m).                              \tag{116.1}
\]
At a node \(x=l_j\) take just \(D_j\), including \(d=1\). Equality for any fixed \(t>0\) occurs exactly when all the positive \(a_i\) coincide.

**Extremal shape.** The bounds on x are the power mean inequalities. Assume \(t\ne0\), maximize the product on the compact slice \(\sum a_i^2=1,\sum a_i^3=x\), and discard the trivial case of zero maximum. Work on the open positive face of a maximizer, freezing all zero coordinates, so \(1+t a_i>0\) on the face near this point. If the entries are not all equal the two constraint gradients are independent. For the log-product the multiplier equation divided by \(a_i\) is
\[
 -\frac{t^2}{1+t a_i}=2\lambda+3\xi a_i.
\]
The left side is strictly concave, so at most two positive values occur, say \(A>B>0\). The Lagrangian second derivative in a B coordinate is
\(B[(d/dB)(-t^2/(1+tB))-3\xi]>0\),
since the derivative at the smaller endpoint exceeds the chord slope. Two repeated B coordinates would admit the tangent difference between them, contradicting the second-order necessary condition. Thus there are m copies of A and one B. With \(mA^2+B^2=1\),
\[
 A_B=-B/(mA),\qquad x_B=3B(B-A)<0,
\]
so as B runs from zero to \(1/\sqrt{m+1}\), x decreases from \(l_m\) to \(l_{m+1}\), determining m and the two values uniquely. In particular x exactly at a node only allows an equal-coordinate maximizer.

**Convexity after exponentiation.** On the positive part of this curve write
\(h(x)=m\log\psi(tA)+\log\psi(tB)\).
Directly
\[
 h'(x)=\frac{t^3}{3(1+tA)(1+tB)},\qquad
 \frac{(e^h)''}{e^h}
 =\frac{t^4}{9(1+tA)^2(1+tB)^2}
 \left[t^2+\frac{mA-B+t(mA^2-B^2)}{mAB(A-B)}\right].
\]
The bracket at \(t=-1/A\) equals \((m-1)/(mA^2)\), and its derivative in t for \(t\ge-1/A\) is at least
\(-2/A+(A^2-B^2)/(AB(A-B))=1/B-1/A>0\).
Thus the product is strictly convex on its positive interval. For \(t<0\), A increases with x, and the product is decreasing wherever positive. Its continuous extension by zero after any cutoff is convex as well. Interpolation to the two endpoint values proves (116.1). Importantly, convexity of h itself would not give this argument: its second derivative can have the adverse sign near the inward focal cutoff.

**How this bears on the pressure obstacle.** Write \(s=\sqrt q=\sqrt{\operatorname{tr}A^2}\) for curvature norm, \(x=\operatorname{tr}A^3/s^3\) on a convex surface (now A denotes the shape operator). Take \(a_i=\kappa_i/s\) and replace t by \(st\). This is simultaneous for inward and outward normal rays. At \(s=0\) the bound holds by setting all factors to 1 with any interpolation. With a tilt \(C\ge b/2\ge0\) define the scalar transforms
\[
 Y_j(s;b,C)=\int_\mathbb R (C+(b/2)\operatorname{sgn}t)
             e^{-bt-t^2/2}D_j(st)\,dt .
\]
For a smooth compact convex stationary body \(H=u-b\) with mass m and probability perimeter P, the normal contact estimate in V43 gives
\[
 P+b(m-1/2)\ge C+P\,[1-E\,\operatorname{lin}_x Y_j(s;b,C)] .     \tag{116.2}
\]
Here \(\operatorname{lin}_x\) denotes the two-node interpolation in (116.1), now with the index m there unrelated to mass. Indeed the weighted interior/exterior volume sum is \(C-b(m-1/2)\); ignoring inward cut points only increases the normal integral. Equation (116.2) is strict if \(C>b/2\) and an unequal positive spectrum occurs on a set of positive area.

At the stationary spherical radius \(r_j-b-j/r_j=0\) put \(s_j=\sqrt j/r_j\), so \(s_j^2+b l_j s_j=1\). Then \(Y_j(s_j;b,C)\le1\) exactly when \(C\le C_j(b)\), by direct equality for the round body. Taking \(C=\min_{1\le j\le d} C_j(b)\) would thus yield the desired intercept bound **if** the scalar comparison at these nodes carried through surface averaging for the actual variable s. The interpolation removes the nonintegral rank ambiguity pointwise, but the required relation between s and x is not automatic: even at a node x, the local curvature norm need not equal its stationary spherical value. In particular (116.2) alone is not a global profile estimate.

### R116a. Signed extension and a quantitative one-point alternative

For **real** \(a_i\) with \(\sum a_i^2=1\), set \(y=\sum a_i^3\). If \(y\ne0\), use (116.1) with \(x=|y|\), changing t on the right to \(t\,\operatorname{sgn}y\); choose adjacent nodes bracketing x on the **whole** positive grid \(j\ge1\), even if the index exceeds the number of coefficients. At \(y=0\) take the limiting value \(e^{-t^2/2}\).

Indeed orient so \(y=x>0\). Maximize with the two moment constraints as above, fixing d but allowing all signs. If the optimizer has both signs and nonzero product with \(t\ne0\), the gradients of the constraints are independent. The same divided multiplier equation yields just two nonzero values \(A>0>B\). If A has multiplicity m, then \(x\le m A^3\le m^{-1/2}\), so \(m\le k=\lfloor1/x^2\rfloor\). Compare the auxiliary nonnegative extremal shape with k copies of \(A_+\) and one \(B_+\), allowing \(B_+=0\) at a node. We have \(A_+\le(x/k)^{1/3}\le A\). The function
\[
 f(a)=\log\psi(ta)/a^2=-t^2\int_0^1 v/(1+vta)\,dv
\]
is concave, strictly for \(t\ne0\), on \([B,A]\), with the continuous value at zero. The original distribution with weights \(a_i^2\) is supported at the two ends of this interval and has mean x. The auxiliary distribution with weights \(A_+^2,B_+^2\) has the same mean and lies inside. Integrating the chord of f shows the original log-product is at most the auxiliary log-product, so the result follows from R116. If the maximizer has no negative entries, R116 already applies. For \(y=0\) use Jensen directly.

A different, not additive, upper bound follows from the same Jensen argument. In unnormalised variables \(q=\sum\kappa_i^2>0,\ p_j=\sum\kappa_i^j,\ z=p_3/q\), before the first cutoff,
\[
 \prod_i\psi(t\kappa_i)
 \ \le\ \exp\!\left(
 q f(z)-\frac{t^4(p_4-p_3^2/q)}{4(1+|t|\max_i|\kappa_i|)^3}\right).
\]
Indeed \(-f''(a)=2t^4\int_0^1 v^3/(1+vta)^3\,dv\); use the variance under weights \(\kappa_i^2/q\). If \(dq>H^2\), then
\[
 p_4-p_3^2/q
 \ge \frac{(q^2-Hp_3)^2}{q(dq-H^2)}
\]
by taking the inner product of \((\kappa_i^2-z\kappa_i)_i\) with \(\mathbf1-(H/q)\kappa\). This last useful sign observation is from Transport. It does not assert that the exponential loss may be multiplied into (116.1).

**Internal check:** the coordinator verified the moment-constrained optimizer, two-value reduction, exclusion of a repeated smaller positive curvature, derivative and cutoff arguments, signed containment/Jensen extension, and variance refinement. The result is pointwise on the curvature vector; a curvature-norm and pressure budget remains necessary for a sharp perimeter theorem.
