# R263. A moving reciprocal cost for the .20 interior

Assume the positive maximizing contact of S-OPTION-23 (hereafter S23), now
\(.18\le b\le .20\). We prove
\[
 \boxed{\quad D<.280,\quad \gamma<.65,\quad \lambda<.33,\quad
 t<.65,\quad \kappa<.65,\quad \lambda/\gamma>.20.\quad}       \tag{263.1}
\]
This is an interior estimate only. The idea is to move the reciprocal price with the conjectured shell displacement. After doing this, a single convex comparison in the displacement suffices on the whole interval; no rank-specific estimates or fourth spectral moment are needed. Keep the notation of S23, R257 and S18. In particular \(U=\Sigma^{-1/2}F\Sigma^{-1/2},\ I(\varphi)=\operatorname{tr}\Sigma\varphi(U),\ G=NF^{-1}-aI_n,\ \epsilon=b^2D,\ C_0=N-F\Sigma^{-1}F,\ c=\operatorname{tr} C_0=\epsilon\kappa,\ v=E(p-1)^2,\ X=y(\Xi+\Lambda-v)/D\). S23 including T263 gives
\[
 .675< y<1-.367\gamma D,\quad
 D<.427,\quad\gamma<.89,\quad\lambda<.539,\quad\kappa<1.22,\quad
 d\le95,\quad N\preceq.627F .
\]
For the last entry use S23 row E. We have \(U\succeq gbI_n\) for \(g=.492\) and \(b\|F^{-1}\|\le2.05\) by R27 as in S23:
\([2+.04(2+.427\cdot.539)]g-.12g^2<.99885\). Put \(e=.0488\), so \(c\le eD\).
Also \(\|\Sigma\|\le1.011\), and \(2b\operatorname{Sym}G\succeq-.042 I_n\) by R255: \(\beta=1.011/.487,\ \beta(.627)/.18<9,\ .08(1-1/\beta)<.042\).

## 1. One parameter per body

Let \(z=(\gamma-.65)_+/.24\in[0,1]\). Set
\[
\begin{array}{lll}
 \gamma_0=.65+.24z,& d_0=.33+.16z,& r_0=\gamma_0-g+(2-g)e,\\
 \omega=.224+.188z,& h=.19+.13z,& \rho=.20+h,\\
 K=1.10+.10z,& m=.275+.195z,& n_0=.192+.10z.
\end{array}
\]
Here m denotes a matrix bound, not the mean curvature norm. Then
\[
 D\le d_0,\quad\|U\|\le a+h,\quad\|\Sigma^{-1}\|\le K,
 \quad\|N\|\le.31,\quad\|G\|\le m,\quad
 E|G\nu|^2/D\le V:=g^2(.04)+.20(\rho+.20g)r_0+em^2 < n_0^2.          \tag{263.2}
\]

For clarity these are the following elementary applications of S23 and R257:

* S23 (1) gives \(D\le(1-g)r_0/[(g-e)^2+(g+.367\gamma_0)r_0]\) since \((g-e)^2>.367r_0^2\). After clearing, the margin for \(d_0\) has positive coefficients, constant \(>.003\).
* Translate the spectral cube as in R257: \(I[(u-gb)(u-a-\omega a)^2]\le b(1-g)\omega^2\). Indeed \(2\omega(g-e)+(g+.367\gamma_0)\omega^2-r_0>.00361-.00741z+.03323z^2>0\). For \(H=(\|U\|-a)_+\), \(\|\Sigma^{-1}\|\le[1+(.20+H)H]/(1-c)\) since \(\Sigma^{-1}=I+U^2-bU+\Sigma^{-1/2}C_0\Sigma^{-1/2}\). At \(H=h\) this upper bound is at most K, by concavity and endpoints after multiplying. The top eigenvalue thus excludes \(H\ge h\) as
\[
 (h+.20(y-g))(h-.20y\omega)^2-.20K(1-g)\omega^2>0 .
\]
Divide by b and compare first at \(b=.20\); use log concavity in y, with all coefficients positive at \(y=.675,1\), constants \(>.000175,.000540\) respectively. Above h the numerator grows faster than \(1+(.20+H)H\) by logarithmic derivatives. Hence \(\|N\|\le1.011\rho^2+c<.31\), using \(D<.427\) for c.
* Split \(J_0=\Sigma^{-1/2}C_0\Sigma^{-1/2}\) at \(Kc/2\) in \(\Sigma^{-1/2}G\Sigma^{1/2}=U-aI+J_0 U^{-1}\). The convex endpoint comparison R251 §2 with \(\alpha=.34\) gives
\[
 \|G\|^2\le1.011(1.34)K\max\left\{\max(.1016^2,L_1^2)+L_1^2/.34,\ (h+L_2)^2+L_2^2/.34\right\}
\]
where
\[
 L_1=.0901+.056z\ge Ke d_0/(.4g),\quad L_2=.0274+.0045z\ge Ke d_0/[2(h+.135)] .
\]
The cleared quadratic margins have coefficients \((.00001728,.0008216,-.0007808)\) and \((.0000956,-.0001502,.0003892)\). Subtracting the three products from \(m^2\) gives cubics with positive constant and linear coefficients and with quadratic coefficient greater than the absolute cubic coefficient.
* The last bound of (263.2) is R251 §3 verbatim: retain \(r_0-I[(u-gb)(u-a)^2]/(bD)\) to pay the two mixed traces simultaneously. One may replace \(e,\gamma_0\) by \(b^2\kappa,\gamma\) in V and \(r_0\) (keeping m). The coefficients of \(n_0^2-V\) exceed \((.000869,.00370,.00190)\).

Write \(L_0=M(I-N)^{-1}=F\Sigma^{-1}-bC_0(I-N)^{-1}\). Then
\[
 \|L_0\|\le R:=\rho+.011,\quad \operatorname{Sym}L_0\succeq .435 b I,\quad
 \|(L_0-aI)\nu\|_2\le (n_0+.007)\sqrt D .
\]
Indeed the Sylvester cost for \(F\Sigma^{-1}-U\) is \(\le1.011K\rho c/4<.004\), and \((1.011 K\rho/4+b/.69)c<.011,\ <.057b\) by \(D<.427\). For the third assertion use \(N=F\Sigma^{-1}F+C_0\); the first two summands \(g^2(.04)+.20(\rho+.20g)r_0\) of V bound \(I[u^2(u-a)^2]/D\), while \(\|F\Sigma^{-1}-aI\|<h+.004<m\). The change to \(L_0\) adds at most \(.20 e\sqrt{.427(.31)}/.69<.007\).

## 2. The reciprocal polar need only be second order

Set \(H=G^\top G,\ \Delta=E(A/p)-M,\ s=.024+.035z\).
In T224.3 use all of H at once, as in S18. V271 gives
\(E(q/p^2)-Q\le\Lambda-[3/(1+D)-.5]v\).
Its proof extends directly here from \(D\le .35\) to \(D<.427\): \(J=1+D-ab\in[.96,1.427]\) keeps the quadratic coefficient negative and
\(1.5(2-J)+1.125ab(2-J)^2/J<1.62<3/1.427\).
Consequently \(3/(1+D)-.5>|L_0|_{\rm HS}^2\), since the latter is at most \(1/.69\) by least squares. Using the tangent fit error \(\le c+(\gamma-\lambda)\epsilon\) gives
\[
 \frac{H:\Delta}{bD}\le
 .20s(\kappa+\gamma)+ B_1\lambda+C_1\sqrt{\lambda/2},
\quad
 B_1=.41\gamma_0d_0\left(\frac{m^2}{8s}-.435\frac{.18}2\right),
\quad C_1=Rm n_0+2s(R+.20)(n_0+.007).
\]
In fact \(|H|_{\rm HS}^2\le m^2|G|_{\rm HS}^2,\ H:L_0\ge .435 b |G|_{\rm HS}^2,\ |G|_{\rm HS}^2\le2.05\gamma D\). The two covariance terms use (263.2), \(|\nu^\top H L_0\nu|\le |G\nu|m R\) and \(\big||L_0\nu|^2-a^2\big|\le(R+.20)|(L_0-aI)\nu|\).

Now use G297 §1 in its unexpanded reciprocal form (S18 §2):
\[
 X\ge\gamma-E(\lambda),\qquad
 E(l)=V+.042\gamma+.20s(\kappa+\gamma)+(B_1-.0529)l+C_1\sqrt{l/2}.        \tag{263.3}
\]
Here \(y(\Lambda-v)/D\ge .675(.18)^2\lambda/2\). The function \(m^2/s\) is convex; replace it by its chord between 0 and 1. The resulting parenthesis is positive and increasing, so after multiplication by \(\gamma_0 d_0\) the resulting upper bound is convex. Thus \(B_1\le .0312+.0455z\), \(C_1\le .027+.072z\) by endpoints. Similarly the constant in E is below \(.07228+.0688z\).

If \(\gamma\ge.65\), set \(q_*=\sqrt{\gamma_0/2}\). T223.2 gives
\(X\le q_*-(\lambda-\gamma_0/2)^2/(\gamma_0q_*)\).
Tangent the upper expression for E at \(l=\gamma_0/2\); its slope in l has absolute value \(<.09\) by \(\sqrt{\gamma_0}>.806\). Completing the square costs \(<.0013\). Therefore
\[
 \gamma_0\le q_*+.07228+.0688z+(-.0217+.0455z)\gamma_0/2
             +(.027+.072z)\sqrt{\gamma_0}/2+.0013<\gamma_0.
\]
Indeed use \(q_*<.5701+.1053z,\ \sqrt{\gamma_0}<.8063+.149z\); the resulting upper polynomial is convex and strictly below .65 and .89 at the endpoints. This contradiction puts \(z=0\).
Then \(E(\lambda)<.07228+.027^2/(8\cdot.0217)<.07649\). T225 gives \(\lambda\le1.005/4+E(\lambda)<.33\). Also \(t<.65\) by T262's last assertion; the .938 floor follows by S22 §1 with the current \(D,\lambda,t\).

## 3. Charge the reduced displacement to the gapped odd field

The price \(s_{\rm odd}=\tfrac14(1-v/D)+\gamma/2-X\) is governed by G306.1 at \(\sigma=.30\) (R262). Using \(d_0=.33,\gamma_0=.65,\lambda<.33,\rho=.39,K=1.10\), \(g=.492\), gives
\[
 s_{\rm odd}+.075\gamma \ge .15(.969\kappa-.084\sqrt\kappa+.113).
\]
Indeed the three unrounded bounds exceed .9699, stay below .08375, and exceed .1137, respectively. In the opposite direction use \(y(\Lambda-v)/D+v/(4D)\ge .4625(.18)^2\lambda\) in (263.3), retaining the actual \(\gamma\) and putting \(.04\kappa\) in place of e in V. For \(g_0=.492-.06032\kappa\), this yields
\[
\begin{split}
 s_{\rm odd}+.075\gamma\ \le\ 
 &.25-.425\gamma+.04(.492)^2+.09768(\gamma-g_0)+.04\kappa(.275)^2\\
 &+.042\gamma+.0048(\kappa+\gamma)+.027^2/(8\cdot.02578).
\end{split}
\]
Since \(\gamma\ge g_0\), substitute \(g_0\) for \(\gamma\) on the right. At \(\kappa=.65\) the right side is below .0971 versus left lower bound above .1012, and the right slope is below .031 versus left slope above .13 thereafter. Thus \(\kappa<.65\); inserting \(e=.026\) in the size formula of §1 gives \(D<.280\). Finally \(\gamma>.452\); (263.3) retains at least \((.09768+.042+.0048)(.65-\gamma)\) of savings from the .07649 cap. Hence \(X^2/\gamma>.32\) already at \(\gamma=.452\) and thereafter by monotonicity; T223.2 forces \(\lambda/\gamma>.20\). This proves (263.1).
