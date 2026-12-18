# S-OPTION-29. Keep the radial displacement in the top summand of the shifted pencil

**Alternate interior entry only.** Take the smooth compact positive T133/T240 maximizing contact of S-OPTION-28, here \(.22\le b\le B=.25\), and assume ordinary stability. With S23 notation,
\[
 D<.443,\quad\gamma<.98,\quad t<.82,\quad\lambda<.60,\quad
 \kappa<1.123,\quad 1-y>.373\gamma D .
\]
Thus by T270a also \(y>.67,\ d\le68,\ \kappa<.954\). No exclusion is asserted. Use the pressure-independent arguments of S11/13/16/23/24, T134, T213/223/246, R255, V276 and G302/306. The new numerical inputs are S28, T268 and T269.

## 1. Pay for the gap by the dimension

Write \(U=\Sigma^{-1/2}F\Sigma^{-1/2},\ W=F^{-1/2}NF^{-1/2},\ G=NF^{-1}-aI,\ K=\|\Sigma^{-1}\|,\ s_*=1.016\ge\|\Sigma\|\). By S28, \(d\le83\). Take \(\sigma=.40\) through d=68 and .34 otherwise, by T268. With \(k=(\sigma/.40)\kappa\), T213 gives \(\gamma-\lambda\ge.40 k\). Given bounds \(D\le D_0,\ k\le k_0,\ D_0\ge.31\), put \(e=B^2 k_0,\ c_*=eD_0\). For \(c=b^2D\kappa\) one has
\[
 yc\le eD,\quad (2y-g)c\le(2-g)eD,\quad
 c/b\le c_*/B,\quad c\le c_*.
\]
Indeed by S23 §1 if \(d\ge69\), then \(y\le(2+B^2(1.27))/(71(.22)^2)<.606\) and \(1+D\le y(2+B^2(1.27))\) gives \(D<.259\).

Initially we can take \(\rho=1.12\ge\|U\|,\ K\le2.06,\ W\preceq wI,\ w=1.39\). Here is a short check. With \(n\ge\|N\|,\ w\ge\|W\|\), use \(K\le(1-n+.22n/w)^{-1}\), \(\|U\|^2\le nK\). S28 starts at \(n=.65,\ w=1.65\), hence \(\|U\|<1.24\). Normalize T213.3 as in S23 §1; at a top W-eigenvalue x with \(q=x-[(1/n-1)x+.22]^{-1}>0\), one gets
\[
 (1.65-x)(1-.22x)\ge.34 q+\frac{.22(.34)}{.34+.22(1.24)}q^2 .
\]
In fact \(H=(F^{-1}-W+bI)^{-1}\preceq [(1/n-1)W+bI]^{-1}\); use the square term in T213.3 on \(W-H\). Hence \(w=1.43\) at \(n=.65\); S22 §2 with that w gives \(n=.615\) since its lower bound for T exceeds .908 at .615. Repeat to get \(w=1.40,\ n=.610\) (lower bound .904), then \(w=1.39\). All three scalar gap comparisons fail already at the indicated x, with margins above .013.

## 2. The displaced cubic

Use S23 §2 with \(L\le1.27\) at entry then \(L\le D_0\lambda_0\); in particular
\[
 1-[2+B^2(2+L)]g+3B^2g^2>0,\quad U,W\succeq gbI,\quad
 \gamma-g+(2-g)e\ \ge\frac{(g-e)^2D}{y-g(1+D)}.             \tag{1}
\]
For the displacement improvement let \(p_0=\gamma D,\ \gamma\le G_0,\ 1-y>\ell_0 p_0\) and take \(\omega\ge0\). Set
\[
 R=G_0-g+(2-g)e-2(g-e)\omega-(g+\ell_0G_0)\omega^2 .
\]
Then
\[
 \frac1b I[(x-gb)(x-a-a\omega)^2]
 \le (1-g)\omega^2+(R/G_0)p_0.
\]
Indeed expand using S23 §2, \(I((x-gb)(x-a))=gD/y-c\), \(a^2I(x-gb)/b=y-g(1+D)\). Before inserting \(D\ge p_0/G_0\) its coefficient on the right is negative. Consequently \(\|U\|<\rho\) follows for \(\rho>B(1+\omega)\) if, on \(0\le p_0\le G_0D_0\),
\[
 [\rho-B(1+\omega)(1-\ell_0 p_0)]^2
 >J_\rho[(1-g)\omega^2+ (R/G_0)p_0],\qquad
 J_\rho=\frac{B(1+\rho^2-.22\rho)}{(1-c_*)(\rho-gB)} .       \tag{2}
\]
Use the top summand as in S23: the quotient of the three numerator factors by \(1+x^2-.22x\) increases above \(B(1+\omega)\). This time the **same** displacement shortens both the center of the square and its available trace. In all the successive substitutions below (2) is tightest at the right endpoint, by its derivative there. The resulting bounds are
\[
 K\le K_1:=\min(2.06,(1+\rho^2-.22\rho)/(1-c_*)),\quad
 w\ge\frac{\max(gB+c_* /(gB),\rho+c_* /\rho)-.22c_*}{1-c_*}.
\]
Here retain the linear term in S11 (4), bounding \((x+c/x-bc)/(1-c)\) at the two endpoints for \(x\in[gb,\rho]\). Use \(c/b\le c_*/B\) at the lower endpoint, with \(c(1/(gb)-.22)\) bounded by \(c_* (1/(gB)-.22)\) since \(c=b^2D\kappa,\ D\kappa\le D_0 k_0\).

## 3. A scalar feedback using the same parity pair

Use S23 §2's u, with \(B=.25\) and \(1-c_*\) unchanged. Use R255 with \(\beta=s_*/.472\) for \(\zeta\): at these w it suffices to take the maximum of
\[
 b^2\left[2-2/\beta+(1+r)(r-3)_+^2/(4\beta)\right],
 \qquad r=\sqrt{\beta w/b}
\]
at \(b=.22,B\) (and at \(r=3\) if crossed). Indeed \(1/r>1/4\) and the polynomial in R255 is convex there. Thus
\[
 t\ge(1-u-\zeta+\zeta z)\gamma,\quad X\ge t-C\sqrt{\lambda t},\qquad
 X^2\le 2z(1-z)\gamma,\quad z=\lambda/\gamma,\quad
 2s=.5(1-v/D)+\gamma-2X
\]
as in S23 §3, using T269 for C. Follow S23 §3 **exactly** for \(\xi=.80,\ A,H,z_1,z_2,f,\gamma_+,\lambda_+,h_+,t_+\), where A,H are the two slopes of the linear lower estimate for X. Use unrounded right sides for intermediate quantities.

For the k bound replace only (2) of S23, by using V276.3 at zero shift. Put
\[
 \begin{split}
 c_1&=B^2D_0h_+/.40,\quad \delta=.5K_1^2s_*^{5/2}\rho\sqrt{c_1},\\
 \Psi_-&=(1-B^2\lambda_+/2)/8
       -(K_1s_*/16)[2B\sqrt{\lambda_+/2}+\sqrt{B\gamma_+\rho}]^2,\\
 m_1&=.967-\tfrac{B^2(.40)}{32}[2(1+B^2/4)(1+\delta)+B/2]^2.
 \end{split}
\]
By §1, \(c\le c_1\); by G302 \(M_*\le\gamma+(1-g)b^2\kappa\), and \(v/D\le b^2\lambda/2\). The net coefficient before the last negative square in V276.3 is at least \((1-B^2/4)^2-.014 B^2>.967\), since \(g\ge.472\). As \(\gamma\ge g/[1+(2-g)B^2/.40]>.38\) by (1), \(\Psi_--\gamma/2<0\), so we may use .40 instead of \(\sigma\) multiplying this last expression. Therefore
\[
 .40[m_1+2(A-H)]k\le .5+(1.20-2H)\gamma-.40\Psi_- .
\]
As in S23 replace \(\gamma\) by \(\gamma_+\) for nonnegative coefficient, by \(g-(2-g)B^2k\) otherwise, and solve for \(k_+\).

## 4. The price of displacement and substitutions

As in S24 §1 we may take \(\omega_{\rm ext}>.636,\ E_{\mu_1}t<s_0=1.106\) in T134. At .25 and .75 the F values by T134 §2 lie in \((.77387270,.77387272),(.60782514,.60782516)\) giving comparison mean \(>.6368\); use \(3.784>6/(2-p(\sqrt8))\) instead of 3.72 in S24 for the upper bound.

For the first two substitutions take \(P=(1-u-\zeta)/(1+s_0\min(1.65,B+\sqrt{t_+D_0/.454}))\) as in S23. Thereafter apply the exact damped regression S24 §2 with \(s=s_0,\ .41\) in place of .47, and \(m=(g/G_0)[1-e/(g^2(1-c_*))]\), to obtain
\[
 P=1-\frac{s_0+B}{1+s_0w}
 \left[w+\frac{gB-w m}{1+s_0gB}\right]
 -\frac{B(1-z_0)}{s_0}\left[\frac{(1+s_0 B)^2}{(1+.41s_0 B)^2}-1\right].
\]
This uses \(\operatorname{Sym}(NF^{-1})\succeq.41 bI\) by R255 at \(w\le1.073\).
In all rows \(z\ge z_0=H^2[g-(2-g)B^2 k_+]/2\), so \(1-y>\ell\gamma D\) for \(\ell\le(P+B z_0/.636)/(1+B/.636)\). Use both D bounds in S23 §4 as appropriate, equivalently
\[
 r=\min(\gamma_+-g+(2-g)B^2 k_+,(g-B^2 k_+)/\sqrt{\ell}),\quad
 D\le\frac{(1-g)r}{(g-B^2k_+)^2+[g+\ell(r+g-(2-g)B^2k_+)]r}.
\]

Here are the substitutions on one contact, **not** rank or pressure charts. Start with \(D_0=1\), initial U,W,K bounds of §1, \(u=.348\); otherwise use the preceding row's displayed bounds. Set \(\omega=0\) in B–D, .33 in E–H. Use \(C=.208\) in A–E, .201 in F–H. Indeed row E implies \(D<.48,\lambda<.72\), and S28 §3 at \((\phi,\beta,\eta)=(.06,.04,.81),\ l=1.71,\ K_{\rm S28}=2.98,\ r_*=.56\) gives
\(m^2\ge1-B^2[1+.38 D+1.71L]>.94^2\)
(keep the affine expression before maximizing over L; m here is Es).

\[
\begin{array}{c|rrrrr|rrrrrr}
 &g&\rho&w&\zeta&u&\gamma_+&t_+&\lambda_+&k_+&\ell&D_+\\\hline
 A&.472&1.120&1.390&.074&.348&2.018&1.245&1.245&2.448&.154&.696\\
 B&.478&1.030&1.243&.070&.311&1.757&1.153&1.084&1.961&.172&.635\\
 C&.481&.922&1.073&.067&.268&1.516&1.063&.934&1.526&.207&.576\\
 D&.483&.824&.930&.067&.221&1.312&.981&.806&1.186&.261&.518\\
 E&.485&.730&.806&.067&.182&1.172&.922&.719&1.039&.312&.479\\
 F&.486&.669&.732&.067&.160&1.088&.880&.665&.990&.345&.459\\
 G&.487&.634&.693&.067&.147&1.051&.864&.642&.964&.364&.447\\
 H&.487&.618&.674&.067&.142&1.037&.857&.633&.954&.373&.443
\end{array}
\]
For reproduction all downstream expressions in any one row use the **unrounded** formulas for \(\gamma_+,t_+,\lambda_+,h_+,k_+,\ell\), not the rounded outputs, with the printed \(g,\rho,w,\zeta,u\). The margins in (2) are above .0000256, the k upper quotients below \(2.44709,1.96092,1.52597,1.18571,1.03885,.98977,.96330,.95306\). P in row H exceeds .48614.

## 5. One final moving width

The H bounds on u and \(\zeta\) give
\(\gamma\le f(z)=2z(1-z)/(.7274036-.0640118z)^2\).
For \(z\le.40\) or \(z\ge.79\), both \(\gamma<.98,\lambda<.60\) follow by monotonicity (\(f(.40)<.975,\ f(.79)<.725\)). The same conclusions hold for \(z\le.79,\ \gamma\le.75\). In the remaining case \(z\in[.40,.79],\ \gamma>.75\), row H's P with actual \(z\ge.40\) gives \(1-y>.45\gamma D>.33D\). Also \(t/\gamma\ge 1-.142-.067=.791\), so \(\lambda\le t\) and T269 allows \(C=.187\).

For this paragraph through the bounds on \(u,\zeta\), write \(D'=D\) when \(d\le68\), \(D'=.31\) when \(d\ge69\). Then the four comparisons of §1 hold with \(D_0=D'\) (in the first case no discount is required); also \(y<1-.33D'\) since \(y<.606\) in the second case. In (2) it is enough to use \(p_0\le G_0 D'\), still with the true displacement \(1-y>.45 p_0\). Write D for this scalar \(D'\) **only** in the formulas and arithmetic checks of this paragraph. Repeat (2) with \(G_0=1.037,\ g=.487,\ e=.954 B^2,\ D_0=D,\ \omega=.33,\ell_0=.45\). It now gives
\[
 \rho=.546+.14D,\qquad w=.55+.30D,\qquad
 u=.121+.036D,\quad \zeta=.067-.041D .
\]
For w use §2; for u use \(y^2e\le(1-.33D)^2 e\) in the reciprocal correction of S23, permitted also under the dimension discount since for \(d\ge69\), \(y^2(.40/.34)\le .606^2(.40/.34)<(1-.33D)^2\). For \(\zeta\), R255 gives \(2b\operatorname{Sym}G\succeq-2b^2(y-.472/1.016)I\), using \(w\le.683\).

Here are short sign checks on \(0\le D\le.443\). The derivative in \(p_0\) of left minus right in (2) at \(p_0=G_0D\), negated and multiplied by \((1-eD)(\rho-gB)\), exceeds \(.0451-.03732D-.0084D^2>0\). At this endpoint multiply the difference itself by the same positive factor: it exceeds
\(.002885-.017896D+.043 D^2\) (the cubic and fourth powers have positive sum), positive by discriminant. The upper w endpoint margin times \((1-eD)\rho\) exceeds \(.00218+.0175D+.00987D^2-.00251D^3\), and the lower endpoint is automatic. The u margin times \(1-eD\) exceeds
\(.00140-.002971D+.00430D^2-.000965D^3>0\).

Thus \(u+\zeta(1-z)\le.137+.049(1-z)\), by endpoints. With the same \(\xi=.80\) this gives \(A>.752,\ H>.681\) and using the unrounded values,
\((2AH)^{-1}<.9741,\ z_1 f(z_1)<.5964\), where f is now for these last two slopes. This proves the uniform \(\gamma,\lambda\) claims. For t use T269's second bound with .182: the upper expression at \(t=.82\) is below .81775. Finally \(\kappa\le(.40/.34) k\) and T270a gives \(y>.67\); then \(d<(1.443-.67(.22)^2)/(.67\cdot.22)^2<65\). Hence indeed \(\kappa=k\).
