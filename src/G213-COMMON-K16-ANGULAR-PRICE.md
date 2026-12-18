# G213. A common angular receipt at the left mixed shoulder, k=16

**Scope.** Assume the T133 pressure and actual normalized tilt of V174. The pointwise statement below uses no assumed derivative sign or integrated inequality. We give an explicit two-row calculation with the normal-projection argument of R204. The stronger support-sensitive G212 is not needed on this short strip. This is not the full spatial inequality.

Let \(t_i=\kappa_i/s,\ \sum t_i^2=1,\ x=\sum t_i^3,\ V=\sum t_i^4-x^2,\ q=s^2,\ G=s^4V,\ H=(1+s)(s-1)^2\). Suppose
\[
 .30\le x\le .38,\quad .94\le s\le1,\quad 0\le h\le .94,\quad d\le64 .
\]
Use T175's hinge \(g(t)=.33(.73)^2((t-.18)_+/.55)^3,\ J=\sum_i t_i(t_i-x)g(t_i),\ 0\le\nu(s)\le s\). (There are no slots beyond its cubic chamber.) Then
\[
 \boxed{\quad
 4(Y_x-Y_\alpha)-bs^3\nu J
 - h^2q\left[\sum_i\frac{t_i^2}{1-bs t_i}-\frac1{1-bs x}\right]
 \ \ge .6409qV .
 \quad}                                                         \tag{213.1}
\]
Here \(Y_x\) is the real equal-angle reference and \(Y_\alpha\) the actual paired normal factor. On that domain \(z\ge .90\) suffices for the height assumption for T175 with the k16 transition in T189: \(z_0\le.96,\ \beta\ge.65/.71,\ r>.88\), hence \(h\le .88 h_L(.94)+.12 h_H(.94)<.94\). The same is true after a nonnegative decrement leaving h nonnegative. There is no lift or low-shape adjustment on this patch. The argument does not require the transition to start exactly at .25820, only these arm and blend bounds.

**Accounting.** Take the operator reserve \(.04675G\) once as in T187 (with \(.006K\) separate). After subtracting either of the following *undiscounted* alternatives, the combined left side in (213.1) plus this reserve still leaves
\[
                  .125 q V-.0625 q(x-u)^2,\qquad u=1/\sqrt{15}.    \tag{213.2}
\]
The alternatives are
\[
 \frac G{1.8q+7H+D G},\quad D\ge0,
\qquad
 \sup_{0\le t\le .040}(2t\sqrt G-wt^2)-.120G+
 \frac{q(x-u)^2}{28-u^2/[.00288(1+s)]},
\quad
 w=1.61+2.38(q-1)+3.8H .
\]
Thus in particular the larger-denominator G196a integrand and T169.1 with the indicated reset are covered if applicable. Indeed, after the reserve the first bill is at most \((1/1.8-.04675(.94)^2)q V<.515qV\); in the second, \(w/q>1.53\) (immediate by expanding), so the G coefficient in \(qV\) units is bounded by \(1/1.53-.16675(.94)^2<.507\). The longitudinal coefficient is below .0625. This is a maximum, not an added pair of bills. The \(.003\mathcal D\) radial debit and downstream ordinary-height scalar sign are **not** included. In particular the .012G and .03475G making up .04675G are not available again in the downstream scalar.

## Proof of (213.1)

Use \((x_-,X,P)=(.30,.34,.666),(.34,.38,.698)\). The slot upper bounds follow from \(x\ge t^3+.125(1-t^2)^{3/2}\), by Cauchy on the other slots. In the \(V>0\) case use \(r=\sum_i t_i^3(t_i-x)^2/V\) as a *moment* in this proof, not the blend. Apply the real-angle projection of R204 §§1–2, with G166's convex hinge secant. Write \(\ell_X(r)=j_X(0)+(j_X(P)-j_X(0))r/P\), where \(j_X(t)=(g(t)/t-g(X)/X)/(t-X)\) with the natural continuous values at zero and X. The function \(g(t)/t\) is convex with nondecreasing second derivative on \([0,P]\), hence \(J/V\le\ell_X(r)\). The last debit in (213.1) follows by the exact resolvent remainder about x. Thus in the R204 test for \(4s(Y_x-Y_\alpha)/V\) it suffices to pay
\[
 b s^5\ell_X(r)+
 \frac{.94^2 b^2s^5}{(1-bsX)^2(1-bsP)}+.6409s^3 .                  \tag{213.3}
\]
It is separately convex in \(b,1/s,r\) by the positive series, with all denominators strictly positive. If V vanishes, the assertion is immediate.

For clarity the following are all changes in the R204 §3/G199-high finite sums. Use \(.25083\le b\le .25342\) and \(C\pm\gamma/2\ge .69626,.44414\) from (174.1) on the outward and inward sides respectively. Put those constants in the packet masses and omit the logarithm of the tilt. Use a single \(1/s\) interval, and split r only at .2,.4,.6 and \(P-x_-\). Write \(V=\lambda V_+\) with \(V_+=xr\) before the latter cut, \(V_+=(P-x)(P-r)\) after. Use two \(\lambda\) intervals cut at .65. On each use the upper \(\lambda\) value at the arithmetic center in \(x,r,b,1/s\) in the dual weights. The separate convexities hold on the indicated rectangles by R204. Use the two R204 rounded normal nodes, packets of length .05 through 5 with inward cutoff \(Xy\le.96\), and the same directed tangent as G166: the tangent to \(e^{-A}/Q\) is \(e^{-A_0}(2+A_0-A-Q/Q_0)/Q_0\). Rounding its positive prefactor down is legal even for a negative bracket because the true integrand is positive. One may take the floor \(Q_0\ge\lfloor10^{10}/75\rfloor/10^{10}\) at the reference point.

The companion G213-replay evaluates exactly the same sums, with integer scaling \(10^{10}\). After paying the first two terms in (213.3) the two endpoint lower bounds in \(10^{-4}s^3\) units are
\[
 \begin{array}{c|rr}
 X&s=.94&s=1\\\hline
 .34&6938&6514\\
 .38&6885&6409
 \end{array}
\]
i.e. the G213-output readback. Separate concavity after also subtracting the last term of (213.3) proves the whole strip. No spectral multiplicities or jets were enumerated.