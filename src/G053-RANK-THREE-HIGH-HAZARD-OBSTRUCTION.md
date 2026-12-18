# G53. The rank-three hazard at an actual slab contact

**Conditional inputs.** Use S10 (convex exterior and dilation), Rank R47 and R51 (polar test and its polynomial certificate at \(\mu=.913\)), Reflections R55,58 (radial identity and calibration notation). These estimates on a compact smooth strictly convex stationary core use even volume-constrained stability, not a pressure-width argument. They are independent of the projective classification. All Gaussian perimeters below are in probability normalization.

In rank three write \(u=x\cdot\nu=H+\mu\) with outward orientation of the convex core \(K\), \(U=Eu,\ V=\operatorname{Var}u,\ q=|A|^2,\ G=|x|^2-u^2\), with normalized Gaussian boundary average \(E\), and let \(m=\gamma(K)\), \(P=P_\gamma(K)\). In this note \(m\) is **interior** volume. No such core satisfies all of
\[
 0<\mu\le.913,\qquad m\ge.715,\qquad
 P\le j_1(m),\qquad P/(1-m)\ge1.58079.                     \tag{53.1}
\]
In particular this excludes a nonslab rank-three tie at \(m\ge.715\) in the entire pressure range left by Reflections R55,58,60. The hazard bound in (53.1) holds at such a tie since \(j_1(.715)/(1-.715)>1.58079\) and the slab hazard increases. It need **not** hold at an arbitrary deficit. In S53's last-contact argument, continuity of the hazard suffices for an approaching sequence. The rank-four threshold may still limit the resulting simultaneous interval.

## 1. A quantitative exterior lemma

Set \(R=R_3(\mu)\), \(R-2/R=\mu\), \(D=R-U\ge0\). By S10 and \(A_3(.899)<1.58028\), we have \(.899<\mu\le.913\), \(1.933<R<1.943\). The new estimate is
\[
                    .027 D+.035 V\le .00375-.27(.913-\mu).        \tag{53.2}
\]
In fact put \(h=U-\mu,\ Q=Eq,\ h_0=R-\mu,\ Q_0=h_0/R\). The centered dilation inequality gives
\(Q\le 1-\mu/U-2V/U^2\), so
\(R^2(Q_0-Q)\ge\mu D+2V\).
For \(s\ge0\), concavity of \(Qh/(h+sQ)\) in the two variables gives
\[
 \frac{Q_0 h_0}{h_0+s Q_0}-\frac{Qh}{h+sQ}
 \ge \frac{R^2(Q_0-Q)+sD}{(R+s)^2}
 \ge \frac{(\mu+s)D+2V}{(R+s)^2}.
\]
For instance this is the perspective of \(x/(1+sx)\). In S10's exterior Jensen estimate the difference between the two exponents is thus at least \(D W_1(t)+V W_2(t)\), where
\[
 W_1(t)=\int_0^t\frac{s(\mu+s)}{(R+s)^2}\,ds,\qquad
 W_2(t)=2\int_0^t\frac{s}{(R+s)^2}\,ds .
\]
Write \(K_R(t)=(1+t/R)^2 e^{-Rt-t^2/2}\) and \(L(\mu)=\int_0^\infty K_R(t)dt=1/A_3(\mu)\). The exponential tangent yields
\[
 (1-m)/P\ge L(\mu)+D\int K_R W_1+V\int K_R W_2 .
\]
For \(z=t/(R+t)\), the two functions are \(Rz/(1-z)+(2R-\mu)\log(1-z)+(R-\mu)z\) and \(2[-\log(1-z)-z]\). Reading off positive coefficients gives
\[
 W_1\ge(\mu/2)\frac{z^2}{1-z}+\frac{2R-\mu}{6}\frac{z^3}{1-z},
 \qquad W_2\ge z^2+\tfrac23 z^3.
\]
Let \(M_i=\int_0^\infty t^i e^{-Rt-t^2/2}dt\). Then
\[
 \int K_R W_1\ge\frac{\mu M_2}{2R^2}+\frac{(R+\mu)M_3}{3R^3}>.027,
 \qquad
 \int K_R W_2\ge\frac{M_2+\frac23 M_2^2/M_0}{R^2}>.035 .
\]
The second estimate uses Cauchy on \(t^3/(R+t)\), since \(R M_1+M_2=M_0\). Also
\[
 -L'(\mu)=
 \frac{M_1+2M_2/R+M_3/R^2+2M_1/R^2+2M_2/R^3}{1+2/R^2}>.27.
\]
These inequalities follow from \(M_0<.4322,\ M_1>.16351,\ M_2>.11278,\ M_3>.10787\) by monotonicity in \(R\), using \(M_0=(1-\Phi(R))/\varphi(R),\, M_1=1-RM_0,\, M_{i+1}=iM_{i-1}-RM_i\) for \(i\ge1\). Here \(\Phi,\varphi\) are standard normal CDF and density. Since \(1/1.58079-1/A_3(.913)<.00371\), this proves (53.2).

## 2. Support and polar bounds

The Cauchy bound \(Q\ge[(U-\mu)^2+V]/2\) and centered dilation imply
\[
 V\le\frac{U^2}{4+U^2}\,[2-(U-\mu)^2-2\mu/U]\le .8D,
\]
because the bracket is \(D[2(R-\mu)-D-2\mu/(UR)]\). By (53.2), \(D<.139\), \(\mu\ge .899+.1D\), and
\[
 V\le V_*(D)=\min(.8D,(.00375-.027D)/.035).
\]
Thus \(E(u-R)^2<.060,\quad E(u-1.6)^2\le (.343-D)^2+V_*(D)<.131\).
For the polar coefficient \(r_0=\mu/(3-Q)\) we have
\[
 r_0\ge\frac{.899+.1D}{3-(1.029-D)^2/2}\ge .362-.09D,\qquad
 r_0+\tfrac{.229}{3}(.135-E(u-1.6)^2)>.3562 .
\]
For the rational comparison, after clearing the denominator the difference is
\(.899+.1D-(.362-.09D)[3-(1.029-D)^2/2]>0\)
by expansion about \(D=.08\). The quadratic comparisons for \(E(u-R)^2\), \(E(u-1.6)^2\), and the last expression need only \(D=0,\ .00375/.055,\ .139\), by piecewise convexity or concavity.

Consequently \(r=|x|\le3.45\). Here are details for applying Rank R51 without any hidden pressure assumption. If the longest pole \(L\ge3.45\), orient \(X=x\cdot e,\ N=\nu\cdot e,\ z=|N|\) at that pole. The rolling support inequality of R47 gives \(u\ge Lz+(1-z)/(L-\mu)\). Thus
\[
 (u-1.6)^2\ge (3.058 z-1.208)_+^2,
\]
since \(1/(3.45-.899)>.392\), and the support lower bound increases in \(L\ge3.45\) whenever the hinge is positive. Use (47.2) with \(\varphi(X)=-XQ_*(X^2),\,Q_*(y)=.316-.0369y+.00431y^2,\lambda=.229\), substituting \(r_0,E(u-1.6)^2\) and the new hinge for their old values. Integration still gives a nonpositive number by the weighted coordinate identity and \(T\succeq r_0(I+2M)\). Compare pointwise to Rank R51 at \(\mu=.913\) in the worst sign \(XN\ge0\): the test polynomial \(Q_*\) is positive and the smaller \(\mu\) only improves the inequality. For \(XN<0\) one can replace the sign by the worst sign before comparison. The loss from changing the hinge is at most \(.229\cdot .002\cdot 2\cdot1.85<.00170\). In the remaining terms the gain is at least
\[
 (1+2z^2)(r_0-.913/2.5763)+.229(.135-E(u-1.6)^2)
 \ \ge\ .3562-.913/2.5763>.00181.
\]
The R51 certificate applies on the full half-line here: its \(S>0\) check beyond \(4.6\) follows also from \(B=s(1+.913Q_*(s^2))\), \(A=2(.913/2.5763)+Q_{*,1}(s^2)\), since for \(s\ge4.6\)
\(B-2A(1.206/3.056)>0\) by expansion in \(s-4.6\) (successive coefficients exceed (4.17,2.14,1.29,.48,.073,.0039)). This contradicts the nonpositive integral.

For the short pole the coordinate bound \(T_e^2\le M_e(1-M_e+\mu T_e)\le(1+\mu T_e)^2/4\) gives \(T_e\le1/(2-\mu)\). If \(K\) lies in the strip \(|x\cdot e|\le1.24\), Reflections R55's monotonicity argument gives
\(T_e\ge (m/P)\,2(1.24)\varphi(1.24)/(2\Phi(1.24)-1)>.926>1/1.087\).
Here \(P\le j_1(.715)<.451\). Thus
\[
                       1.24<u\le r\le3.45 .
\]

## 3. Radial cost and application

With Reflections R55 notation write \(\mathcal D=r^2-2-\mu r\) (distinct from \(D=R-U\)), and \(B_3(\mu)=\rho_3(R)+\mu(F_3(R)-.5)\), \(W=P+\mu(m-.5)\). Then
\[
 (B_3-W)/P=E G K_0,\quad K_0=a_0\,u/(r+u)-b_0,\qquad
 a_0=[1+(r^2-2)J/\mathcal D]/r^2,\quad b_0=J(2r-\mu)/(r\mathcal D^2),
\]
\[
 J=\frac{\rho_3(R)-\rho_3(r)+\mu(F_3(R)-F_3(r))}{\rho_3(r)}.
\]
The required pointwise bound is a relaxed R58:
\[
 G K_0\le .13(R-u)^2+h(t)(t-2-\mu u)-2 h'(t)G,\qquad
 t=r^2,\quad h(t)=.0027(t-R^2)_+^2.                         \tag{53.3}
\]
After integrating the last two terms disappear by the tangential position divergence. Consequently
\[
 B_3-W< .451\cdot .13\cdot .060<.00352 .
\]
On the other hand \(B_3-W\ge B_3(\mu)-j_1(.715)-\mu(.715-.5)>.00398\), a contradiction. Indeed \(j_1(v)+\mu(v-.5)\) decreases on \([.715,1)\), and as a function of \(\mu\) the last difference decreases up to .913 since \(F_3(R)<.715\). The scalar bounds here and in §§1–2 follow, for example, from \(F_3(r)=2\Phi(r)-1-2r\varphi(r)\) and the Gaussian exponential Taylor series through orders 43 and 44 on \([0,3.45^2/2]\), with \(1.06915462<F_1^{-1}(.715)<1.06915464\), \(1.9425660<R_3(.913)<1.9425661\).

### Verification of the relaxed kernel (53.3)

Put \(x=|r-R|,\ \varepsilon=\operatorname{sgn}(r-R),\ j=J/x^2,\ L=r+2/R\), using limits at zero. For \(r<R\), \(j\ge j_-=\frac12+R^{-2}-x/6+x^2/4\) by R55 §3. Its estimates remain valid here with \(2/R^3<.278\), \(x\le.703\): in the linear and quadratic coefficients it suffices to use \(\mu(1+2/R^2)\le1.5,\ 2/R^3\ge .25,\ 1+2/R^2\ge1.5\) as there. Also \(K_0\) decreases in \(j\) as \(2r(2r-\mu)>(r^2-2)\mathcal D\), immediate for \(r^2\ge2\), and for \(r^2<2\) by \(r\ge1.24\).

For \(r>R\) use
\[
 j_a=q_0+q_1 x+.35 x^2+.05 x^3+.10 x^4\le j\le 3.25,\qquad
 q_0=\tfrac12+1/R^2,\quad q_1=(1+(R^2-4)q_0)/(3R).
\]
For the lower bound the residual
\((r^2-2)(1+x^2j_a)-\mu r-r(x^2j_a)'\)
has zero coefficients through degree 2, and degrees 3–8 exceed respectively \(.04,.01,.14,.10,.43,.09\) by substitution using \(1.933\le R\le1.943\). For the upper bound \(j\) increases above \(R\) by R55's density comparison, since \(.899>2\cdot .278\). At fixed upper radius \(J\) decreases in \(\mu\), hence \(j\le J(3.45,.899)/(3.45-1.943)^2<3.25\). This uses \(J(3.45,.899)<7.307\). It suffices by affinity to check \(j_a\) and \(3.25\).

In each check, put \(y=r-u,\ c=.13,\ p=.0027\) above \(R\) and \(p=0\) below, \(T=x(r+R)\). Set
\[
 a_0=[1+\varepsilon(r^2-2)xj/L]/r^2,\quad b_0=j(2r-\mu)/(rL^2),
 \quad K_1=a_0/2-b_0+4pT,
\]
\[
 A=c+a_0/2+K_1,\quad B=\varepsilon c x+rK_1-\mu p T^2/2,\quad
 C=x[c+p x(r+R)^2L].
\]
The required inequality is \(Ay^2-2By+xC\ge0\) by expansion. For \(j_-,j_a\) use \(xAC>B^2\); for \(j=3.25\) use \(.84 x A\ge B,\ C\ge.84 B\) and the argument of R55 §4. Namely if \(B>0\) these imply the discriminant estimate, if \(B\le0,A\ge0\) all terms are nonnegative, and if \(A<0\), use \(y\le r\) and \(rA-B=r(c+a_0/2)-cx+\mu p T^2/2>0\) above \(R\).

Here is a short positive-coefficient certificate in the convention of R58. Let \(F=2r^2 L^2(R/2)^5,\ a=FA,\ b_1=FB,\ c_1=FC\). Expand each indicated polynomial in the Bernstein basis of its indicated degree on the displayed \(x\) interval, then put \(R=1.938+.005v\). The last column lower-bounds the least over the Bernstein coefficients of the constant term minus the sum of absolute values of the nonconstant coefficients in \(v\). All tests are rational polynomial identities. For a polynomial \(P(x,R)\) of degree \(d\) in \(x\) the coefficient in position \(i\) over \([l,h]\) is explicitly
\(\sum_{j=0}^i\binom{i}j (h-l)^j\partial_x^j P(l,R)/(\binom dj j!)\).

| branch | polynomial | x interval | degree | minimum exceeds |
|---|---|---|---:|---:|
| \(j_-\) | \((x a c_1-b_1^2)/x^2\) | \([0,.703]\) | 14 | 9.45 |
| \(j_a\) | \((x a c_1-b_1^2)/x^2\) | \([0,1.52]\) | 16 | 20.24 |
| \(3.25\) | \(.84 x a-b_1\) | \([0,1.52]\) | 8 | 6.01 |
| \(3.25\) | \(c_1-.84 b_1\) | \([0,1.2]\) | 9 | 10.01 |
| \(3.25\) | \(c_1-.84 b_1\) | \([1.2,1.52]\) | 9 | 1.36 |

The divisions by \(x^2\) are exact since \(B(0)=C(0)=0\) for the first two branches. At \(r=R\) take the continuous limit. This proves (53.3), and with it the stated exclusion at and before a possible slab tie in the sense of (53.1). No claim about lower masses or rank-four contacts is made here.


Audits: Stability separately checked the convex Jensen improvement and the support/polar transfer. A separate exact-rational check reproduced all five kernel margins; the first actual polynomial has degree 12, and degree elevation to 14 preserves the lower bound. This excludes the stated high-hazard rank-three case, not arbitrary rank-three deficits.
