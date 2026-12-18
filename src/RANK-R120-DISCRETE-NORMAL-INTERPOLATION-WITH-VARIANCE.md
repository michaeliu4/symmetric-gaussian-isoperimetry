# Rank R120. A simultaneous variance penalty for the discrete normal Jacobian

This sharpens [R116](R116-DISCRETE-SHAPE-CHORD-FOR-NORMAL-JACOBIANS.md). It is a spectral inequality, not a prescribed profile formula.

## R120. Discrete normal interpolation **with** a simultaneous shape-deficit factor

Here is the strengthening of R116 needed when a spectral comparison costs fourth moments. It uses no geometry or computation. For nonnegative \(a_i\), \(\sum_i a_i^2=1\), put
\[
 x=\sum a_i^3,\quad y=\sum a_i^4,\quad
 V=y-x^2=\sum a_i^2(a_i-x)^2,\quad m=\lfloor x^{-2}\rfloor,\quad
 d_m=4+\frac{18}{4m-2}.
\]
For every real t,
\[
 \prod_i\psi(t a_i)\le
 \exp(-\lambda V)\ \operatorname{lin}_x D_j(t), \qquad
 \lambda=
 \begin{cases}
 t^4/d_m,&t\le0,\\
 t^4/\max\{4(1+t x^{1/3})^3,\ d_m(1+t/\sqrt m)^3\},&t>0.
 \end{cases}                                                     \tag{120.1}
\]
Use the notation of R116, including the single-rank value at nodes. This is a **joint** variance penalty and integer-rank interpolation, unlike combining two separate upper bounds by taking their minimum. No sign claim for mixed-sign principal curvatures here; R116a still applies in that case.

Fix t nonzero and x. Maximize the left-hand product times \(e^{\lambda V}\), dropping the trivial zero-product case. The divided derivative in the R116 multiplier argument now has the form
\[
 g(a)=-t^2/(1+ta)+4\lambda a^2
\]
because x is constrained. On positive entries at a feasible point, \(a\le x^{1/3}\), and \(g''=-2t^4/(1+ta)^3+8\lambda\le0\), strictly in the interior by (120.1). Thus the same two-root and no-repeated-smaller-root argument gives either equal nonzero entries or m copies of A and one B with \(0<B<A\). At a node only the former can maximize and \(V=0\) there, proving the claim. At non-nodes use the arc \(mA^2+B^2=1\) as in R116. **Keep \(\lambda\) fixed at its original value** along this whole arc. Only the denominator bound \(d_m(1+t_+/\sqrt m)^3\) is needed for the next convexity argument, not the bound in terms of the moving x.

On the positive part put \(h=m\log\psi(tA)+\log\psi(tB)\), \(U=1+tA,\ W=1+tB,\ c=B/A,\)
\[
 C=\frac{mA-B}{mAB(A-B)}=\frac{(m-c)(m+c^2)}{mc(1-c)},\qquad
 D=\frac{mA^2-B^2}{mAB(A-B)} .
\]
Here \(C\ge4m-2\) since
\[
 (m-c)(m+c^2)-(4m-2)mc(1-c)
 =m^2(1-2c)^2+mc(1-c)-c^3\ge(1-c)^3.
\]
Also \(C\ge m+c^2\) since \(m-c\ge mc(1-c)\). Derivatives below are with respect to the arc variable x. R116 and \(y'=4(A+B)/3\) give
\[
 h'=\frac{t^3}{3UW},\quad h''=\frac{t^4(C+tD)}{9U^2W^2},
 \quad V'=\frac43(A+B)-2x,\quad V''=-\frac49 C-2 .
\]
For positive t, \(D\ge AC\), so
\[
 h''\ge\frac{t^4 C}{9(1+t/\sqrt m)^3}
 \ge \lambda (4 C/9+2).
\]
Thus \(h+\lambda V\) is convex, enough for its exponential.

For negative \(t=-u\), put \(\xi=uA\in(0,1)\). One has
\[
 C-uD+u^2=CUW+\frac{\xi(m-1)(m+c^2)W}{m(1-c)}
 \ge CUW.
\]
Consequently \(9UW(h''+(h')^2)\ge t^4 C\). Further
\(V'\le 2A/3\), since \(x/A=(m+c^3)/(m+c^2)\) and \(2c^2/(m+c^2)\le1\). Hence
\[
 9UW\, e^{-h-\lambda V} (e^{h+\lambda V})''
 \ge t^4 C-\lambda\big[(18+4C)UW+6u^3 V'\big]
 \ge t^4 C-\lambda(18+4C)\ge0.
\]
Indeed the square bracket is at most
\((18+4C)(1-\xi)+4(m+c^2)\xi^3\).
When A reaches the negative-t cutoff, the product extends continuously by zero toward larger x, preserving convexity because it is nonnegative and tends to zero at the cutoff. Thus for either sign the penalized product is below the chord joining its endpoint values, where \(V=0\). This proves (120.1).

For \(s=\sqrt q,\ a_i=\kappa_i/s\) the interpolation applies with \(t\) replaced by \(s t\), directly inside the two normal integrals in R116. The variance cost now vanishes quadratically as an extra flat eigenvalue starts from zero, without an adverse first-order term. One still needs an integrated curvature-norm inequality: (120.1) says nothing by itself about whether s is on the favorable side of the stationary spherical norms.

### R120a. Signed version

Flip the tuple and t as in R116a so \(x=\sum a_i^3\ge0\). Write \(L\in[1/\sqrt2,1]\), \(J=\sqrt{1-L^2}\) for the unique pair \(L^3-J^3=x\), so every coordinate belongs to \([-J,L]\): the remaining coordinates' cube sum has absolute value at most their squared norm to the power \(3/2\). Use (120.1) with its \(\lambda\) replaced by
\[
 \min\left(\lambda,\,\frac{t^4}{4\max(1+tL,1-tJ)^3}\right).
\]
For \(x=0\) use the second bound alone and \(e^{-t^2/2}\) as the discrete interpolant.

On the pre-cutoff portion of \([-J,L]\) the divided derivative g remains strictly concave, and so does \(f(a)=\log\psi(ta)/a^2+\lambda a^2\), by the integral formula in R116a. A positive-product mixed-sign maximizer of the penalized quantity therefore has two nonzero values, one positive and one negative. Their interval contains the auxiliary nonnegative arc pair from R116a at the same x. Integrate the chord of f against squared-coordinate weights to compare the penalized quantities, then apply R120; if \(x=0\) apply Jensen to f instead. At a nonnegative maximizer R120 applies directly. This proves the signed claim without any further rank restriction.

**Independent internal check:** the coordinator verified the multiplier concavity, the one-small-entry extremizer, both convexity calculations including the negative inward cut, and the signed containment and chord argument. No assumption about real hypersurface pressure is supplied by this pointwise inequality.
