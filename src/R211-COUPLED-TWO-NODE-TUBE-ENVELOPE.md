# R211. A mixed two-sided support rule at fixed fourth moment

This is an unconditional finite spectral inequality, not a high-pressure closure. In R207–209 notation let \(\alpha_i\ge0\) (zeros allowed), \(\sum\alpha_i^2=1,\ c=\sum\alpha_i,\ x=\sum\alpha_i^3,\ V=\sum\alpha_i^4-x^2,\ \psi(t)=(1+t)_+e^{-t},\ P_\alpha(t)=\prod_i\psi(\alpha_i t)\). Here and below assume \(V>0\); at zero the nonzero entries coincide and no angular price is needed. Define for any \(P>x>Q>0\)
\[
 w_P=\frac{x-Q}{P-Q},\quad w_Q=1-w_P,\quad
 {\cal P}(P,Q;t)=\psi(Pt)^{w_P/P^2}\psi(Qt)^{w_Q/Q^2}.
\]
Let \(U\) be the unique root in \((x,1)\) of \(U^2(U-x)^2=V(1-U^2)\), and \(R=x-V/(U-x)=(x-U^3)/(1-U^2)\). Let \(P_-,Q_-\) be the larger and smaller roots of
\[
 P_-+Q_-=x+\mu_-,\qquad P_-Q_-=x\mu_--V,\qquad \mu_-=\frac{cV}{cx-1}.
\]
Then
\[
 0<Q_-\le R < x < P_-\le\max_i\alpha_i\le U,\qquad
 P_\alpha(t)\le
 \begin{cases}
 {\cal P}(U,R;t)&t\ge0,\\
 {\cal P}(P_-,Q_-;t)&t\le0.
 \end{cases}                                                    \tag{211.1}
\]
The **upper pair** has exactly one copy of U. The **lower pair** has formal occupancy \(c^2+(cx-1)^2/V\le d\), where d is the total number of slots. Both pairs have at least one copy of their larger value. At a single large spike with all remaining positive slots equal, both rules are exact simultaneously. This result does not assume that an arbitrary intermediate occupancy is integer.

## Proof

On \(\alpha_i>0\) take the probability law of \(u=\alpha_i\) under weights \(\alpha_i^2\), with mean x, variance V, \(E(1/u)=c\) and \(E(1/u^2)\le d\). Define \(\mu=E[u(u-x)^2]/V\). The monic polynomial
\(H(u)=(u-x)(u-\mu)-V\)
is orthogonal to 1 and u, with roots \(P>x>Q\) in the closed convex hull of the positive entries. Indeed \(E[(u-Q)H(u)]=0\) gives P as a weighted mean with weights proportional to \((u-Q)^2\), and similarly for Q. Thus the pair \(P,Q\) exactly matches moments up to degree three with weights \(w_P,w_Q\). In particular \((P-x)(x-Q)=V\).

By cubic Hermite interpolation for \(1/u\), whose fourth derivative is positive, \(c\ge w_P/P+w_Q/Q=\mu/(x\mu-V)\). This implies \(\mu\ge\mu_-\); strict Jensen gives \(cx>1\). On the other side, with \(t_*=\max\alpha_i>x\), the actual law places at least \(t_*^2\) mass there. Cauchy on the other entries gives
\(V\ge t_*^2(t_*-x)^2/(1-t_*^2)\).
The right side increases strictly, hence \(P\le t_*\le U\). The larger and smaller roots both increase with \(\mu\) by differentiation of \((P-x)(P-\mu)=V\) and \(Q=x-V/(P-x)\). Consequently
\(\mu_-\le\mu\le\mu_+:=U-V/(U-x)\).
The lower pair has positive product \(V/(cx-1)\). Since \(w_P=V/[V+(P-x)^2]\), each larger multiplicity \(w_P/P^2\) is at least its endpoint value 1 at U. For the lower pair its inverse moment is exactly c, and \(1/u\) is affine on the pair, hence the second inverse moment is \(c^2+(cx-1)^2/V\). This is at most d by ordinary Cauchy on the actual law, using \(\mathrm{Cov}(u,1/u)=1-cx\).

If the original product is not already zero, use
\[
 \frac{\log\psi(tu)}{u^2}=-\int_0^t\frac{v}{1+vu}\,dv .
\]
Its fourth u derivative is \(-24\int_0^t v^5(1+vu)^{-5}dv\le0\) for either sign. Thus cubic Hermite interpolation at the pair \(P,Q\) gives an upper bound for its expectation. The resulting logarithmic pair value has derivative at fixed \(x,V\)
\[
 \partial_\mu\log{\cal P}(P,Q;t)=
 V\int_0^t\frac{v^4\,dv}{[(1+vP)(1+vQ)]^2}.
\]
Indeed \(E_{P,Q}(1+vu)^{-1}=(1+v\mu)/[(1+vP)(1+vQ)]\). The derivative is positive outward and negative inward. Taking the corresponding endpoints proves (211.1), with no passage through a clipping pole. At a clipped original product the bound is automatic.

## Joint pressure and hinge bounds from the same U,R

For \(0\le e<1/U\), quadratic interpolation to \(u/(1-eu)\), tangent at R and meeting at U, is an upper bound by the sign of its third derivative. Thus exactly
\[
 \sum_i\frac{\alpha_i^3}{1-e\alpha_i}
 \le \frac{x}{1-ex}+
 \frac{eV}{(1-ex)(1-eU)(1-eR)}.                                  \tag{211.2}
\]
This is for the **unclipped** price, so it suffices if the threshold L is no smaller than \(sU\), with \(e=bs\). For smaller L a separate tail debit is still required.

For the proposed hinge \(g(t)=.33\cdot.73^2[(t-.24)_+/.49]^3\) to .73 followed by \(t^2\min(.36,.33+.30(t-.73))\), put \(J=\sum_i\alpha_i(\alpha_i-x)g(\alpha_i)\). Then
\[
 0\le J\le1.145 V,\quad
 J\le U(U-x)g(U)\left[1+\frac{1-U^2}{U^2}
              \left(\frac{(R-.24)_+}{U-.24}\right)^2\right]               \tag{211.3}
\]
when \(U>.24\); below it \(J=0\). The first follows by covariance and the Lipschitz constant of \(g(t)/t\): on the cubic section its derivative increases to \(.33(3\cdot.73/.49-1)<1.145\); beyond it the derivative is at most .66, with continuous values at the two corners.

For the second let \(q=\min(R,.24)\). On \(u>\max(x,.24)\) the ratio
\((u-x)g(u)/[u(u-q)^2]\)
is increasing up to U. Through .73 this follows from the logarithmic derivative \(1/(u-x)+3/(u-.24)-1/u-2/(u-q)>0\). Above .73 use monotonicity of \(g(u)/u^2\) and \((x-2q)u+qx>0\), since then \(x\ge U^3\ge.73^3>2q/(1+q)\). Elsewhere the numerator is nonpositive. Hence the termwise quadratic majorant obtained by taking the ratio at U is valid globally. Average it against the probability law, and evaluate the quadratic exactly at the upper pair with weights \(U^2,1-U^2\); this gives (211.3). The correction vanishes at high-support spikes with \(R\le.24\).

Equations (211.1)–(211.3) can be used jointly for a spectral objective at a fixed fourth moment, with no independent charge of a second angular rebate. In the pressure range under investigation they remove the need to assume any monotonicity of the combined two-sided tube in the skew parameter.