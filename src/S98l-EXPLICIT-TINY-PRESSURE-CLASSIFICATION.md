# S98l. An explicit (very small) pressure neighborhood by clipped logarithmic drift

**Internally checked theorem, restricted scope.** Put \(c=\pi^{-1/2}\) and \(b_0=\exp(-10^{10000})\). At mass \(m_0\ge1/2\), take any actual centrally symmetric Gaussian minimizer with smooth compact convex essential core in rank \(d+1\ge2\), stationarity \(H=u-b,\ 0<b\le b_0\), and \(-b\) a supergradient of the profile. This applies either to a prescribed-dimensional profile **when these hypotheses hold**, or to \(I_\infty\) with the G029 attainment and free-factor reduction off half. Assume the B053 half bound. Then the essential core is a centered ball. More precisely, writing \(P\) for the perimeter, for \(1\le j\le d\) put \(R_j-j/R_j=b\) with \(R_j>0\), and
\[
 C_j=\rho_{j+1}(R_j)+b(F_{j+1}(R_j)-1/2),\qquad C=\min_{1\le j\le d}C_j .
\]
Then \(P+b(m_0-1/2)=C_d=C\).

The constant is deliberately extremely small. This concerns a **pressure** interval, not every pressure with \(b\ll1\) informally. It does not itself furnish a specific mass interval, preclude isolated large pressures or remove convexity in prescribed dimension. It is an effective variant in the minimizing setting of Rank R125, not an effective version of its full stable nonminimizer statement. Relative entropy and the large-curvature hinge are from R125. The changes are a direct small-parameter start from T129, a short discrete interpolation argument, and a clipped logarithm in place of the tensor potential in the final step. No enumeration of dimensions or surfaces is involved.

## 1. Global budgets and exact spherical prices

Use the probability-normalized Gaussian surface expectation E, \(A=d\nu\succeq0,\ u=\mathbf x\cdot\nu,\ s=|A|>0,\ q=s^2,\ \mathscr D=\Delta_\Sigma-\mathbf x^\top\cdot\nabla_\Sigma\), with \(\mathbf x^\top\) tangential. The strict positivity follows from \(H\ge0,\ \mathscr DH=H-uq\le H\) by the strong minimum principle. T129 §4 and R27 give
\[
 0<X=1-Eq\le10 b^2,\qquad E(s-1)^2(s+1)\le19 b^2,\quad
 E\operatorname{tr}A^3\le8b,\qquad b\sqrt d\le2.
\]
The supergradient and the half value give \(P\ge c-b(m_0-1/2)>.55\), while a slab gives \(P<1\). By Cauchy and \(H=u-b\),
\((E q)^2\le(E\operatorname{tr}A^3)(U-b)\), \(U=Eu\); also \(U-b\le\sqrt d\) by \(\operatorname{tr}A\le\sqrt d\,s\). Thus
\[
 (9b)^{-1}\le U-b\le\sqrt d\le2/b,\qquad
 u/U\le1+18 s,\qquad .99<\bar s=Es\le1.
\]
Comparison with the round rank \(j+1\) cylinder at the **same** mass gives \(P+b(m_0-1/2)\le C\), since the maximum of its perimeter plus the linear pressure term occurs at \(R_j\).

For \(0<a\le1\) use also real \(j=1/a^2\), continuous radius \(\sigma(a)=(\sqrt{4+b^2a^2}-ba)/2\) so \(\sigma^2+ba\sigma=1,\ R_j=1/(a\sigma)\). Define
\[
 Y(a,s)=\int_{\mathbb R}(C+\tfrac b2\operatorname{sgn}t)e^{-t^2/2-bt}
      [(1+ast)_+e^{-ast}]^{1/a^2}\,dt,\quad
 \ell(a)=1-Y(a,\sigma(a)).
\]
At zero a the factor is \(e^{-s^2t^2/2}\). Substituting \(z=R_j+t\) in the integral gives
\[
             \ell(a)=\frac{C_j-C}{\rho_{j+1}(R_j)} .
\]
Indeed the exponential times the principal factor at the node is \(\rho_{j+1}(R_j+t)/\rho_{j+1}(R_j)\) on \(t\ge -R_j\). No interpolation over noninteger dimensions is assumed valid for competitors.

Here are elementary price estimates. Put \(p_j=\rho_{j+1}(\sqrt j)\). One-sided Stirling at \((j+1)/2\) gives
\[
 \log(p_j/c)=\tfrac12-\tfrac j2\log(1+1/j)-R,\quad 0\le R\le1/[6(j+1)].
\]
Using \(u-u^2/2\le\log(1+u)\le u-u^2/(2(1+u))\), the log lies in \([1/(12(j+1)),1/(4j)]\); thus \(c+a^2/48\le p_j\le c+a^2\). The modal mass satisfies
\(0\le1/2-F_{j+1}(\sqrt j)\le a/3\). To see this, the centered modal kernel is \(G_a=(1+at)_+^{1/a^2}e^{-t/a}\) as in the gamma-mode step of S98g §2. The \(\chi\)-density shifted to its mode is proportional to \(e^{-t^2/2}G_a(t)\), not \(G_a\) alone. On \(t>0\), \((G_a(t)-G_a(-t))/(G_a(t)+G_a(-t))\) is nondecreasing: the log-ratio has derivative \(2at^2/(1-a^2t^2)\) up to the cutoff. Hence weighting by the decreasing \(e^{-t^2/2}\) can only decrease the signed fraction, by the covariance inequality under the folded \(G_a\) law. The integral of \(G_a\) divided by \(\sqrt{2\pi}\) is at least 1 and its signed integral in those units is between zero (the positive side pointwise dominates) and \((2/3)\sqrt{2/\pi}\,a\). The mode step is independent of the subsequent S98g normalization correction. Equivalently, for the positive and negative roots \(p,-q'\) of \(t-\log(1+t)=L\), one has \(p\ge q'/(1-2q'/3)\) by differentiation, so \(d(p-q')/dL\le4/3\); integrating \(e^{-L/a^2}\) yields that signed bound.

By maximizing at \(R_j\) and using \(R_j-\sqrt j\le b,\ p_j<1\),
\[
 p_j-ba/3\le C_j\le p_j+b^2,\qquad
 1/2< p_j e^{-b^2}\le\rho_{j+1}(R_j)<1.
\]
The density bound uses the log derivative on the segment from the mode. Minimizing the lower estimate and choosing \(j=d\) in the upper gives \(c-2b^2\le C\le c+82 b^2\). Both tube weights are positive, \(0\le Y\le2\) by domination, and
\[
 |\ell(a)|\le200(a^2+b^2),\qquad \ell(a)\ge .01a^2\quad\text{for }a\ge200 b.
\]
The strict bounds have ample room by the displayed estimates.

Pointwise write \(a_i=\kappa_i/s\), use weights \(a_i^2\) with notation \(\langle\cdot\rangle\), and set \(x=\langle a\rangle=\operatorname{tr}(A/s)^3,\ V=\langle(a-x)^2\rangle\). Then \(d^{-1/2}\le x\le1\). Positive-part normal integration and weighted AM–GM give the decisive inequality
\[
       E\langle 1-Y(a,s)\rangle
       \le 1-\frac{C-b(m_0-1/2)}P \le0.                                  \tag{l.1}
\]
These are the same exterior and interior nearest-foot inequalities as T127, now with price C and tilt 1. The linear term is exactly the physical pressure, not a free multiple of b.

## 2. A discrete budget and the local Taylor sign

Write \(v_j=j^{-1/2}\), \(I(x)=\operatorname{lin}_x \ell(v_j)\) by linear interpolation between consecutive nodes. Then \(I\ge0,\ I\le400(x^2+b^2)\) and \(I\ge.01 x^2\) if \(x\ge300 b\), since both incident nodes are in \([x/\sqrt2,\sqrt2 x]\). Define the nonnegative budget
\[
 D=(1+s)(s-\sigma(x))^2+V+I(x),\qquad \mathcal B=ED,\qquad
 \delta=s^2-1+bs x.
\]
One has \(\mathcal B\le10^5 b\). Indeed \(E x\le8E(xs^3)+\Pr(s<1/2)\le65b\), \(V\le x\), \(1-\sigma(x)\le b\); use §1. Also
\[
 E[s^3;s>2]\le4\mathcal B,\qquad E[\delta^2;s\le2]\le16\mathcal B,\quad
 (1+s)(s-\sigma(x))^2\le\delta^2.                                        \tag{l.2}
\]
These follow by factoring \(\delta=(s-\sigma(x))(s+1/\sigma(x))\).

An elementary quantitative interpolation observation is
\[
              \operatorname{lin}_x(v_j-x)^2\le160 x^2 V .
\]
Let \(N=\#\{a_i>x/2\}\). The discarded sum of squares is at most \(4V/x^2\), and \(|\sum_{\rm kept} a_i^2(a_i-x)|\le4V/x\) since the total is zero. On kept indices
\[
 0\le x^2-a_i^2+2a_i^2(a_i-x)/x=(a_i-x)^2(1+2a_i/x)
 \le 8(a_i-x)^2 a_i^2/x^2.
\]
Thus \(|Nx^2-1|\le20 V/x^2\). When \(Nx^2\ge1/2\), some node \(v_N\) is within \(40V/x\) of x. The interpolation variance is the product of the two distances to adjacent nodes, whose spacing is at most \(2 x^3\) by the mean value formula or rationalization. Otherwise \(V>x^2/40\) and the spacing bound alone suffices. At a node the variance is zero.

Fix \(\epsilon=10^{-30}\), and call the region
\[
                  |s-1|\le\epsilon,\qquad \max a_i\le\epsilon
\]
good. For \(a\le2\epsilon\) put
\(L(a)=-Y_s(a,\sigma(a))/(2\sigma(a)+ba)\), extending by its endpoint value for larger a. The derivative bounds of R135 (only the first three, each \(\le10^5\), are needed) imply
\[
 .249<L<.251,\quad {\rm Lip}(L)<10^{-20},\quad
 .16\le\ell''\le.17\quad (a\le2\epsilon).
\]
Indeed at \(a=b=0,\ s=1,\ C=c\) the derivatives \(Y_s,Y_{ss},Y_{sa},Y_{aa}\) are \(-1/2,1/4,0,-1/6\); the parameter shifts cost \(<10^{-22}\) even in the second derivatives by the mean value theorem, and \(|\sigma'|\le b,\ |\sigma''|\le b^2\). For \(\delta_a=s^2-1+bsa\), Taylor in \(\delta_a\) on the good region gives
\[
 1-Y(a,s)\ge\ell(a)+L(a)\delta_a-.095\delta_a^2.
\]
In fact the center second derivative of Y in this variable is \(3/16\), by \(Y_{ss}/(2s+ba)^2-2Y_s/(2s+ba)^3\); throughout the segment the same bound with .19 holds.

At good points \(\langle\ell(a)\rangle\ge\ell(x)+.08V\), whereas \(I(x)\le\ell(x)+.085(160 x^2)V\). Moreover \(\langle L(a)\delta_a\rangle\ge L(x)\delta-10^{-20}b s V-\!10^{-20}|\delta|\sqrt V\) and \(\langle\delta_a^2\rangle=\delta^2+b^2 s^2V\). Hence
\[
        \langle1-Y(a,s)\rangle\ge I(x)+.07V+L(x)\delta-.096\delta^2.
                                                                        \tag{l.3}
\]
On the complement of the good region we have
\[
 E[1+s^3;\text{not good}]\le10^{190}\mathcal B.                           \tag{l.4}
\]
For \(s>2\) use (l.2); otherwise either \(|s-\sigma(x)|\ge\epsilon/2\) or \(x\ge\epsilon^3\), with \(I(x)\ge.01\epsilon^6\) in the latter case. The enormous loss here is for an initial bootstrap only.

## 3. Relative budgets before entropy

Let \(K=|\nabla A|^2-|\nabla s|^2\ge0,\ T=EK\), \(z=u/U-1,\ B=b/U,\ L_u=X-B,\ \Theta=\mathcal B+b^2 T\). In particular
\[
 \mathscr D A=(1-q)A-bA^2,\quad
 \mathscr D s=-s\delta+K/s,\qquad
 \mathscr D u=(1-q)u-b .
\]
Let \(Q_c(f,g)\) be the ordinary even index form \(Q(f,g)=E[\nabla f\cdot\nabla g-(1+q)fg]\) on \(f-(Ef)u/U,\ g-(Eg)u/U\). Ordinary stability gives \(Q_c\succeq0\). As in T124/R125,
\[
\begin{split}
 0\le Q_c(1)&=L_u-2Ez^2,\qquad L_u=E(q-1)z,\\
 Q_c(1,g)&=E(1-q)g-(Eg)B+2E[(g-(Eg)u/U)z],\\
 0\le Q_c(s)&=b E x s^3-T-2E(s-\bar s u/U)^2-\bar s^2 B .
\end{split}                                                           \tag{l.5}
\]
Throughout, a one-argument Q denotes its diagonal. The formula for \(L_u\) also follows by integrating \(\mathscr D u\). In particular \(T\le8b^2\), and \(E(u/U)^2\le 2\).

Useful relative estimates are
\[
  \operatorname{Var}x\le40(T+\mathcal B),\quad
  \operatorname{Var}s\le100\Theta,\quad
  L_u\le10^4\Theta,\qquad T\le\bar s^2 E\delta+10^5\Theta.             \tag{l.6}
\]
Indeed set \(\bar x=E(sx)/\bar s\). The ground-state identity for \(Q(s(x-\bar x))\ge0\) gives
\[
 E[(2s^2-bxs^3+K)(x-\bar x)^2]\le E s^2|\nabla x|^2\le9T,
\]
using \(s^2|\nabla(A/s)|^2=K\). On \([1/2,2]\) the coefficient is \(>.4\), on \(s>2\) its adverse part costs \(\le4b\mathcal B\) by (l.2), and \(\Pr(s<1/2)\le5\mathcal B\). This proves the first estimate. For the second use \(s=(s-\sigma(x))+\sigma(x)\) and \({\rm Lip}(\sigma)\le b\). For the third, \(L_u=E(q-\bar s^2)z\) is at most
\(3\sqrt{100\Theta L_u/2}+100\mathcal B\), splitting at 2 and using \(u/U\le1+18s\). For the last, expand
\[
 T\le \bar s^2(E\delta+L_u)
       +b\{2\bar s^2\operatorname{Cov}(x,s)+E[x(s+2\bar s)(s-\bar s)^2]\}.
\]
The covariance term after multiplication by b is at most \(130\Theta\) in absolute value including the factor 2, by the first two bounds. Split the last expectation at 2 and use (l.2).

Here is a convenient two-pass form. If \(E[1+s^3;\text{not good}]\le D_0\mathcal B\) for \(D_0\ge1\), then
\[
 |E\delta|\le 1000 D_0\mathcal B+10^{-16}\sqrt{\mathcal B(T+\mathcal B)}
             +100\Theta,\qquad
 T\le10^6 D_0\mathcal B .                                                \tag{l.7}
\]
For the upper bound use (l.1), (l.3), \(0\le Y\le2\), (l.2) and \(|\delta|\le2(1+s^3)\); the integral on the whole surface of \(L(x)\delta\) is at most \(6D_0\mathcal B\). Replace L by its mean: on \(s\le2\) the cost is at most \(4\sqrt{\mathcal B}\cdot10^{-20}\sqrt{40(T+\mathcal B)}\) by (l.6), and on \(s>2\) use \(|L-EL|\le1\). Divide by \(EL>.249\). For the other direction \(Es\delta=E K/s\ge0\), and
\[
 |\operatorname{Cov}(s,\delta)|\le40\sqrt{\Theta\mathcal B}+8\mathcal B
\]
by the same split and \(|s-\bar s|\delta\) in absolute value at most \(2s^3\) on the upper tail. Now (l.6) and \(b\le b_0\) give the second assertion by Young. In particular, using (l.4),
\[
 T\le10^{196}\mathcal B,\qquad
 \operatorname{Var}s\le200\mathcal B,\qquad L_u\le 2\cdot10^4\mathcal B.
                                                                         \tag{l.8}
\]

## 4. A relative tail estimate with explicit constants

We prove
\[
 E[1+s^3;\ |s-1|\ge\epsilon\ \text{or}\ x\ge\epsilon^3]
              \le10^{-200}\mathcal B.                                   \tag{l.9}
\]
This is the rare-tail argument of R125 §3 with large safety factors. There is no a priori curvature cap. If \(\mathcal B=0\) skip directly to the equality discussion. Otherwise put \(\lambda=10^{-2000}\), and let \(\mathcal A=\{|s-1|\ge\lambda\ \text{or}\ x\ge\lambda\}\).

**Probability.** Use f equal to one on \(\mathcal A\), zero where \(\max(|s-1|,x)\le\lambda/2\), affine between in the maximum. On its support \(D\ge10^{-4004}\), using the price bound or \(|s-\sigma(x)|\ge\lambda/4\). Thus \(\Pr(f\ne0)\le10^{4004}\mathcal B\). Wherever the gradient is active, \(s\in[.99,1.01],\ \max a_i^2\le x^{2/3}\le\lambda^{2/3}\), so by Codazzi \(|\nabla s|^2\le K\) and \(s^2|\nabla x|^2\le 9K\). Consequently \(E|\nabla f|^2\le10^{4200}\mathcal B\), by (l.8).

Use Brendle's submanifold log-Sobolev inequality (Corollary 2 of arXiv:1908.10360 with \(\sqrt2\) dilation), in the R125 normalization
\[
 \operatorname{Ent}_E(f^2)
 \le 2E|\nabla f|^2+[\log(\sqrt{2\pi}P)+b^2/2]Ef^2.
\]
Lipschitz approximation on the compact boundary suffices. The bracket is \(<2\); the entropy is at least \(Ef^2\log(1/\Pr(f\ne0))\). Since \(\mathcal B\le10^5 b,\ b\le b_0\), the logarithm exceeds \(10^{9999}\) when the support has positive probability. We obtain
\[
 \Pr(\mathcal A)\le 10^{-5700}\mathcal B,\qquad
 E[1+s^2;\mathcal A]\le10^{-1800}\mathcal B.                             \tag{l.10}
\]
For the second estimate use Hölder and (l.2) on \(s>2\), and boundedness elsewhere.

**Upper cubic tail with a large normalized eigenvalue.** Write \(M=\kappa_{\max},\ r=10^{-600},\ h=(M-r)_+\). By the convex spectral chain rule
\(\mathscr D h\ge\mathbf1_{M>r}[(1-q)M-bM^2]\) weakly. One can apply the ordinary chain rule to smooth convex approximations of this function of the matrix A in parallel frames; outside the hinge the contraction of every subgradient with \(\mathscr D A\) has the stated value even at a repeated eigenvalue. The value exactly on the hinge is immaterial on multiplication by h. Thus
\[
 Q(h)\le E[-2h^2+r h(q-1)+b h M^2].
\]
The support with \(h>0\) is in \(\mathcal A\), since if \(s\le2\) there then \(x\ge(M/s)^3>(r/2)^3>\lambda\). Hence the positive terms above cost at most \((r+b)(4\mathcal B+8\Pr(\mathcal A))\). By (l.10), \(Eh^2\le10^{-1800}\mathcal B,\ Eh\le10^{-3000}\mathcal B\). The correction to \(Q_c(h)\) costs at most \(10^{-1000}\mathcal B\) using \((\mathscr D+q+1)(u/U)=2u/U-B,\ E(u/U)^2\le2\). Thus
\[
 0\le Q_c(h)\le10^{-590}\mathcal B,\qquad
 |Q_c(1,h)|\le10^{-290}\mathcal B
\]
by Cauchy and (l.8). By (l.5), Cauchy with \(Ez^2\le10^4\mathcal B\), and the bound on Eh, we get \(E[(q-1)h;s>2]\le10^{-280}\mathcal B\). Since \(M\ge sx\), on \(s>2,\ x\ge.01\) the integrand dominates \(.003s^3\). Thus the cubic tail there costs at most \(10^{-270}\mathcal B\).

**Diffuse upper tail.** Take \(g=(s-1.5)_+\beta(x)\), with \(\beta\) one on \(x\le.01\), zero on \(x\ge.02\) and linearly interpolated. On the active region \(\max a_i^2\le(.02)^{2/3}\), so again \(|\nabla s|^2\le K\). Hence
\(E|\nabla g|^2\le10^6 T\). Ordinary stability of \(g-Eg\) and \(Eq\le1\) give \(E q g^2\le10^{204}\mathcal B\), using \(E g^2\le10^{-1800}\mathcal B\). Therefore
\(E[s^4;s>2,x\le.01]\le10^{206}\mathcal B\); by Hölder with (l.10) the cubic cost here is \(<10^{-1000}\mathcal B\). Together with the preceding region and (l.10) this proves (l.9).

## 5. Clipped logarithmic drift

With (l.9) we may now take \(D_0=1\) in (l.7). In particular
\[
       T\le10^6\mathcal B,\quad |E\delta|\le10^6\mathcal B,\quad
       \operatorname{Var}x\le10^8\mathcal B.                              \tag{l.11}
\]
We prove
\[
 E\delta\ge .48\,E[\delta^2;\text{good}]-10^{-10}\mathcal B .             \tag{l.12}
\]

First control possibly large derivative costs on the exceptional set. Let \(a_0=1+\epsilon/2\). Use a convex radial function \(G(s)\) with derivative 0 below \(a_0\), equal to \(s-a_0\) on \([a_0,2]\), constant thereafter. Integrating its drift gives
\[
 E\big[G''|\nabla s|^2+(G'/s)K\big]=E[G' s\delta].
\]
On \(s\ge a_0\) the RHS in absolute value costs at most \(10^{-199}\mathcal B\) by the proof of (l.9): the inclusion in \(\mathcal A\) holds also with \(\epsilon/2\), and the \(s>2\) bounds are unchanged. The LHS integrand is nonnegative, and at least \((\epsilon/4)|\nabla A|^2\) for \(1+\epsilon\le s\le 1.5\). Hence
\[
             E[|\nabla A|^2;1+\epsilon\le s\le1.5]\le10^{-167}\mathcal B .
                                                                            \tag{l.13}
\]
The scalar chain rules with continuous piecewise \(C^1\) Lipschitz derivatives hold by integration by parts; the gradient vanishes a.e. on a level set.

Put \(\tau=.001\), \(J(A)=\tfrac12\sum_i(\kappa_i-\tau/2)_+^2\). The spectral Hessian is nonnegative and controls \(\sum_{\kappa_i>\tau,k}|\nabla_k A_{ii}|^2\) in a principal frame: for a smooth convex scalar summand the diagonal entries have coefficient its second derivative, and the off-diagonal coefficients are divided differences of its increasing first derivative. Approximate the summand by smoothing only near its hinge with a nonnegative symmetric mollifier of support \(<\tau/4\), so its first two derivatives stay 0 below \(\tau/4\), it agrees with the derivatives of the quadratic above \(\tau\), and the Hessian bounds apply at multiple eigenvalues by continuity. On \(s\le1.5\), \(J\le s^2,\ |\nabla_A J|\le s\), including such approximations. Multiply J by a \(C^2\) radial cutoff \(\theta(s)\) equal to 1 through \(1.2\), 0 from \(1.5\), \(0\le\theta\le1,\ |\theta'|+|\theta''|\le10^3\) (a rescaled quintic smoothstep works). Integrating the drift of \(\theta J\), the first derivative term paired with \((1-q)A-bA^2\) costs at most \(10^5\Pr(\mathcal A)\) since a nonzero derivative requires a curvature \(>\tau/4\). Hessian terms differentiating the cutoff cost at most \(10^5 E[|\nabla A|^2;1.2\le s\le1.5]\). The remaining Hessian term is nonnegative. Thus
\[
 E\left[\sum_{\kappa_i>\tau,k}|\nabla_k A_{ii}|^2;\ s\le1.2\right]
       \le 10^{-160}\mathcal B.                                            \tag{l.14}
\]

Define \(\varphi(1)=0,\ \varphi'(s)=\eta(s)/s\), where \(\eta=1\) for \(|s-1|\le\epsilon\), vanishes for \(|s-1|\ge 2\epsilon\) and interpolates linearly in the two gaps. Then
\[
 E(\eta\delta)
  =E\left[\eta\frac{|\nabla A|^2-2|\nabla s|^2}{s^2}
                      +\frac{\eta'}s|\nabla s|^2\right].
\]
The adverse ramp \(\eta'<0\) costs at most \(10^{-136}\mathcal B\) by (l.13). On the support split \(\partial_k s=\sum_i a_i\nabla_k A_{ii}\) at \(\tau\). Codazzi multiplicities \(3-2\mathbf1_{i=k}\) on the low part and Cauchy on the high part give
\[
 |\nabla s|^2\le
 \frac{1.001}3(1+2(\tau/.99)^2)|\nabla A|^2
       +1001\sum_{\kappa_i>\tau,k}|\nabla_k A_{ii}|^2.
\]
The coefficient of the full gradient is \(<1/2.99\). Using (l.14), \(\eta\ge\eta^2\), and (l.9) to replace \(\eta\delta\) by \(\delta\), we obtain
\[
                  E\delta\ge .99 E|\nabla\varphi|^2-10^{-130}\mathcal B .
\]
Since \(\varphi\) is even, ordinary stability gives
\[
 E|\nabla\varphi|^2\ge E[(1+q)(\varphi-E\varphi)^2]
 \ge(2-3\epsilon)\operatorname{Var}\varphi-10^{-195}\mathcal B .
\]
Here \(|\varphi|\le1\) and the last error uses (l.9). On two independent copies in \(|s-1|\le\epsilon\), the difference of \(\varphi\) dominates the difference of s in absolute value times \(1/(1+\epsilon)\). In the two-copy variance formula the discarded pairs contribute at most \(10^{-195}\mathcal B\) to \(\operatorname{Var}s\), by (l.9) and \(Eq\le1\). Hence
\[
              E\delta\ge1.97\operatorname{Var}s-10^{-125}\mathcal B .
\]

To relate this to the square in (l.12), compare \(\delta\) on good points with \(\bar s^2-1+b\bar s E x\). This constant equals \(E\delta-\operatorname{Var}s-b\operatorname{Cov}(s,x)\), of absolute value at most \(10^7\mathcal B\) by (l.8),(l.11). Also \(s+\bar s\le2+\epsilon\) there. Thus
\[
 \sqrt{E[\delta^2;\text{good}]}
 \le (2+\epsilon+b)\sqrt{\operatorname{Var}s}
       +b\sqrt{\operatorname{Var}x}+10^7\mathcal B .
\]
Squaring and using \(\mathcal B\le10^5 b\) gives \(E[\delta^2;\text{good}]\le4.02\operatorname{Var}s+10^{-100}\mathcal B\). This proves (l.12).

## 6. Strict comparison unless spherical

Return to (l.3) and replace \(L(x)\) by its mean. The cost in expectation is at most \(10^{-14}\mathcal B\) by Cauchy, (l.2),(l.11) and \({\rm Lip}(L)<10^{-20}\). The error replacing the good-set integral of \(\delta\) by the full integral costs at most \(10^{-195}\mathcal B\) by (l.9); the same bound applies to the other exceptional terms \(1-Y,I,V\). Thus by (l.12),
\[
 E\langle1-Y\rangle
 \ge E[I(x)+.07 V]+(.249\cdot.48-.096)E[\delta^2;\text{good}]
               -10^{-8}\mathcal B
 \ge .02\mathcal B .
\]
The final inequality uses (l.2) and the fact that \((1+s)(s-\sigma(x))^2\le4(1+s^3)\) off the good region. This contradicts (l.1) unless \(\mathcal B=0\).

Equality forces \(V=0\) at every point and \(s=\sigma(x)>0\). Thus all positive normalized curvatures equal x, so \(x=1/\sqrt j\) at integer positive rank j, constant by continuity on the connected boundary of the convex core. Tangency at a farthest point to a containing origin-centered ball makes all principal curvatures there positive, so \(j=d\). Consequently \(A=I/R_d\) on every tangent space; differentiation of \(\mathbf x-R_d\nu\) and central symmetry give the centered sphere. Since \(I(v_d)=0\), one has \(C=C_d\), proving the claim.

**Limits.** This estimate directly concerns actual compact convex minimizing cores with the T129 §4 budgets. It supplies an explicit but exceptionally small uniform cutoff, not a practical bridge to the last checked finite phases. It uses B053, whose own inputs include scalar certificates; the present proof does not remove those inherited costs. In particular it is not a proof for every prescribed ambient problem.
**Review record.** Rank cold-checked all six sections (the modal Gaussian factor was corrected during review), and the coordinator independently checked the tail, clipped logarithm and equality sections. The inherited entropy inequality is [Brendle, Corollary 2](https://arxiv.org/abs/1908.10360); applying it after the (sqrt2) dilation gives precisely the factor 2 on the test gradient and the Gaussian perimeter normalization used above. No practical cutoff or full fixed-dimensional claim is inferred.
