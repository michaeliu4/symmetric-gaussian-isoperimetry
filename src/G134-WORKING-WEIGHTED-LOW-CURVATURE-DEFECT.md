# G134. Weighted Simons ratio and a purely relative angular leakage estimate

Use a smooth compact centrally symmetric convex stationary essential boundary of dimension \(d\ge2\), \(H=u-b,\ b>0\), \(A=d\nu,\ H=\operatorname{tr}A,\ q=s^2=\operatorname{tr}A^2\). Use normalized Gaussian surface expectation E. As in T124, H and s are positive. Put
\[
 x=\operatorname{tr}A^3/s^3,\quad
 \Theta=\operatorname{tr}A^3-q^2/H,\quad
 G=\operatorname{tr}A^4-q(sx)^2,\quad
 K=|\nabla A|^2-|\nabla s|^2.
\]
The identities in §1 need no stability. Sections 2–3 use ordinary even volume stability and R27/S80. This is not a full obstruction to a maximizing knot.

## 1. Weights without any derivative loss

For every nonnegative nondecreasing \(C^1\) function \(\Phi\) of \(r=s/H\),
\[
 b E\frac{\Phi(r)}r\Theta
 = E\frac{\Phi(r)}r K+
     E\Phi'(r)|\nabla s-s\nabla\log H|^2 .                           \tag{134.1}
\]
Indeed, \(\mathscr D H=(1-q)H-bq,\ \mathscr D s=(1-q)s-b\operatorname{tr}A^3/s+K/s\). Thus
\((\mathscr D+2\nabla\log H\cdot\nabla)r=(K-b\Theta)/(sH)\).
Pair against \(\Phi(r)\) in the \(H^2\)-weighted law and integrate by parts. In particular for \(\eta\ge0\),
\[
 E(1+\eta b H/s)K\le b E(1+\eta b H/s)\Theta
\]
by taking \(\Phi(r)=r+\eta b\). With \(\eta=0\), V93 also gives the averaged obstruction
\[
              E G\le .62 E K\le .62 b E\Theta .                    \tag{134.2}
\]
For clarity, \(G=\min_y\sum\kappa_i^2(\kappa_i-y)^2\), the minimizer being \(y=sx\), and \(\Theta=\min_y\sum\kappa_i(\kappa_i-y)^2\), the minimizer \(q/H\). Thus \(G\ge\kappa_{\min}\Theta\), strictly wherever \(\Theta>0,\ \kappa_{\min}>0\): equality would force the \(\kappa_i\)-weighted mean to equal every curvature larger than the positive minimum, which is impossible. If \(\Theta=0\) everywhere, (134.1) forces K and the displayed derivative square to vanish, so \(A/H\) is parallel. The farthest point is strictly convex and therefore umbilic by \(\Theta=0\); Codazzi yields the centered sphere. Hence in any nonround example \(E\Theta>0\), and for every \(\rho>.62\) the low-curvature sector carries
\[
 E\sum_{\kappa_i<\rho b}\kappa_i(\kappa_i-sx)^2
 \ \ge\ (1-.62/\rho)E\Theta.                                        \tag{134.3}
\]
Indeed its complementary sum is bounded by \(EG/(\rho b)\). The weaker pointwise corollary \(\kappa_{\min}<.62 b\) somewhere is not the point; G42 already detects an active direction below \(b/2\) under its own hypotheses.

## 2. Relative covariance with no standalone radial term

Let
\[
 h=s+b,\qquad W=A/s+x\nu\nu^\top,\qquad C=E(hW)/(E h),\qquad
 h_0=\min H>0,\qquad \eta=2/h_0+2/h_0^2.
\]
Then
\[
                  E q|W-C|_F^2
       \ \le\ 1.797\, b E(1+\eta b H/s)\Theta .                    \tag{134.4}
\]
There is no additive \(E(s-1)^2(s+1)\) price, nor any reliance on \(x\) being pointwise bounded away from one.

In fact \(L=\mathscr D+1+q\) satisfies the simple shifted supersolution identity
\[
              Lh=2h-b+b q(1-x)+K/s\ge 2h-b .
\]
Apply ordinary even stability componentwise to \(h(W-C)\), centered by construction. Since \(h(2h-b)=(s+b)(2s+b)\ge2q\), the product rule gives
\[
 2 E q|W-C|_F^2\le E h^2|\nabla W|_F^2 .
\]
As in V95, \(q|\nabla W|^2=K+2G+q|\nabla x|^2\). The exact normal slot cancels the common umbilic rotation, leaving the two mixed blocks of size squared G divided by q. Cauchy gives
\(q|\nabla x|^2\le9(\sum (\kappa_i/s)^4-x^2)K\le(4/3)K\)
since the parenthesis is at most \(x^{4/3}-x^2\le4/27\).
For \(w=(1+b/s)^2\), the V93 parameter \(2-sw'/w=2+2b/(s+b)\) lies in \([2,4]\), whence \(E w G\le .63 E w K\). Finally
\[
 w\le1+\eta bH/s
\]
because \(b/s\le b\sqrt d/H\le 2/h_0\) by R27 and the trace inequality. Combine with (134.1), using \((7/3+1.26)/2<1.797\).

## 3. Quantitative spectral leakage

Let \(Q=E q,\ M=EA,\ S=E\nu\nu^\top\). The ordinary S80 inequality yields \(M\succeq b[I-(1-Q)S]/(3-Q)\succeq b Q I/(3-Q)\) since \(Q\le1-b/U<1\) by centered dilation. Thus \(C\succeq c_0 b I\) with
\[
                  c_0=Q/[(3-Q)(Es+b)] .
\]
Whenever sharper estimates on M are available, \(c_0\) can instead be any lower bound for \(\lambda_{\min}(M)/(b(E s+b))\). On tangent principal directions W has eigenvalues \(a_i=\kappa_i/s\), so diagonal restriction in (134.4) gives
\[
 E\sum_i(c_0 b s-\kappa_i)_+^2
 \ \le\ 1.797\,b E(1+\eta b H/s)\Theta
 \ \le\ 1.797(1+2\eta)b E\Theta .                                  \tag{134.5}
\]
In particular for any \(0<\theta<c_0\), the q-weighted count of \(a_i<\theta b\), multiplied by \(b^2(c_0-\theta)^2\), has the same upper bound. This controls leakage below a normalized spectral threshold without assuming a pointwise lower bound for any curvature. Equations (134.3) and (134.5) give a necessary joint constraint on any nonround pressure contact. On their own they do not close it: the upper estimate counts below a threshold at most about \(.5b\) in the normalized spectrum, while the lower estimate detects the absolute threshold \(\rho b\) with \(\rho>.62\). Neither the radial conversion nor the middle spectral band is free.

**Status.** The coordinator checked the exact weighted quotient identity; the subsequent defect route is preserved as working and does not settle any tie.
