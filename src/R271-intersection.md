# R271. Intersect the opposite pressure before taking the moving upper envelope

**Conditional interior result.** In S28 (S-OPTION-28) notation, let
\[
 .22\le b\le .25,\qquad .65\le y\le1-.33\gamma D,\qquad
 (D,\gamma,\lambda,\kappa)\le(.50,1,.60,1),\qquad t\le.85.
\]
Assume ordinary stability on the positive T133/T240 core, and odd gap \(\sigma=.40\) as in T268 on this core. Then
\[
 \boxed{D<.34,\quad\gamma<.70,\quad\lambda<.37,\quad\kappa<.66,\quad t<.69.} \tag{271.1}
\]
All four parameters are measured on one body. In R265 the two opposing faces were treated separately. Here the odd lower estimate is retained **on the high angular face as well**, to price its simultaneous normal loss. The covariance cancellation R270 enables the same multiplier on every face. No assertion is made here that these starting conditions have been reached.

### 1. The one-parameter pencil

Use R265 §1 and R270 notation, with \(g=.486,\ B=.25,\ \alpha=.156,\ T=1.016,\ \beta=2.082\). The R27 floor \(U\succeq gb I\) follows from \([2+(2+.50\cdot.60)B^2]g-3B^2g^2<.99758\); also \(3-Q<\beta,\ b\|F^{-1}\|\le\beta\). With \(z\) least in \([0,1]\) impose
\[
 \gamma\le G_*=.70+.30z,\qquad \kappa\le k=.66+.34z .
\]
Put
\[
\begin{array}{ll}
 e=k/16,\quad \gamma_-=g-1.514e,\quad r_0=G_*-\gamma_-,&
 d_*=.374+.13z,\quad\omega=.262+.246z,\quad h=.235+.182z,\\
 K=1.136+.187z,\quad\rho=B+h,\quad m=.308+.281z,&
 n=.249+.16z,\quad L_1=.074+.098z,\quad L_2=.023+.014z .
\end{array}
\]
The geometric estimates of R265 §1 give
\[
\begin{gathered}
 \gamma\ge\gamma_-,\quad D\le d_*,\quad \|U\|\le a+h,\quad
 \|\Sigma^{-1}\|\le K,\quad \|G\|\le m,\\
 \mathcal N\le V:=g^2B^2+B(\rho+gB)(\gamma-g+1.514\kappa/16)
                     +\kappa m^2/16 \le V_*<n^2 ,                 \tag{271.2}
\end{gathered}
\]
where the star substitutes \(G_*,k\). Here and below m is a matrix bound, not \(E\sqrt q\). The last line retains actual \(\gamma,\kappa\) via R251 §3. For clarity these are the checks for the single interpolation:

* As in R263 the size numerator \(d_*[(g-e)^2+(g+.33G_*)r_0]-(1-g)r_0\) exceeds \(.0060-.0271z+.0445z^2\) and the translation numerator \(2(g-e)\omega+(g+.33G_*)\omega^2-r_0\) exceeds \(.0058-.0253z+.0456z^2\). Both are positive; the size fraction increases in \(\gamma\) by \((g-e)^2>.33r_0^2\).
* \(K(1-ed_*)-1-\rho h\) is concave with minimum \(>.0031\). The translated summand \((h+B(y-g))(h-By\omega)^2-BK(1-g)\omega^2\) has positive coefficients at \(y=.65\); at \(1\) it exceeds \(.000423-.000389z+.000781z^2\). Use log concavity and the same increasing quotient above h as R263.
* The margins \(2gBL_1-Ked_*\), \(2(h+.65B)L_2-Ked_*\) exceed .00012 and .00075 respectively by expansion (for the latter combine the quadratic and cubic coefficients). Subtract from \(m^2\) each R265 midpoint bound
\[
 TK(1+\alpha)\left[B^2(1-g)^2+L_1^2/\alpha,\quad
 (1+1/\alpha)L_1^2,\quad(h+L_2)^2+L_2^2/\alpha\right].
\]
The first two differences are concave with endpoint minima \(>.0259,.0062\), respectively; the last exceeds \(.00152+.01728z-.00581z^2\).
Finally \(V_*\) has ascending coefficients
\((.0605925003\ldots,.0721003141\ldots,.02204928,.001677921875)\); the margin for \(n^2\) exceeds .0014.
* \(W=F^{-1/2}NF^{-1/2}\preceq.75I\) by S23 §2: use \(\max\{gB+ed_* /(gB),\rho+ed_* /\rho\}/(1-ed_*)\). Thus \(T\beta(.75)/.22<9\) and R255 gives \(2b\,\operatorname{Sym}G\succeq-.066I\) since \(2B^2(1-1/(T\beta))<.066\). By the Sylvester estimate of T265 §1, \(\|L-U\|\le TK\rho c/4\) for \(L=F\Sigma^{-1}\), so \(L_-=.44(.22)\) and \(L_+=\rho+TK\rho ed_*/4\) work in R270.

### 2. The compensated polar

Use \(s=.042+.052z,\ u=.90\) in R270. V271 extends exactly as in R263: \(j=1+D-ab\in[.9375,1.50]\) gives \(1.5(2-j)+1.125ab(2-j)^2/j<1.68<3/1.50\) and the degree-two coefficient is negative. Thus the price \(3/(1+D)-.5\ge1.5>K\) is available. Both endpoints of the scalar pressure comparison in R270 §2 are \(\le p_*:=.0525+.054z\), by the vertex and the concave endpoint margins.
Write
\[
\begin{split}
 p_0&=u^2 B d_*(m^2/(8s)-L_-/2),\\
 A&=.99V+.0694\gamma+u^2 B s(\kappa+\gamma),\\
 P&=p_0(\beta\gamma-2V),\\
 C&=u^2\{n[(1+TK)p_*/2+Ked_*]
            +s(L_++B)e[1+d_*(K+\beta^2 k d_*)]\}.
\end{split}
\]
R270.2, with two root tangents at 1 in C, gives
\[
 \gamma-X\le A+(P-.0751)\lambda+C\sqrt{\lambda/2}.                \tag{271.3}
\]
Indeed \(.066u+.65(.22)^2/2>.0751\), and \(p_0\le.01772+.02443z\), so \(.99-2\lambda p_0>.939\). The latter bound follows from convexity and endpoints, since \(m^2/s\) is increasing and convex. At \(\gamma=G_*\) we therefore have
\[
 \gamma-X\le A_0+(P_0-.0751)\lambda+C_0\sqrt{\lambda/2}
                       -(.026+.022z)(k-\kappa),                   \tag{271.4}
\]
where
\[
 A_0=.1202+.1422z,\qquad P_0=.0237+.0529z,\qquad C_0=.0169+.0505z .
\]
Here \(A_*,C\) have nonnegative coefficients, with endpoints below \(.12014,.26233\) and \(.01683,.06734\), respectively. Use also the upper chord on \(p_0\) times \(\beta G_*-2(.06059+.07210z)\); the product is convex increasing with the asserted endpoints. The \(\kappa\) slope is at least
\[
 .939[1.514 B(\rho+gB)+m^2]/16+u^2Bs>.026+.022z
\]
by constant and linear coefficients.

### 3. The shared odd cost

Use V276.3 at \(\omega_{\rm odd}=0\), \(\sigma=.40\); its \(\delta<.108\) and \(\Psi>.08355\) follow from \(c\le.50/16,\rho\le.667,K\le1.323,\lambda\le.60,\gamma\le1\). Since \(M_*\le\gamma+.514b^2\kappa\), the retained coefficient of \(\kappa\) there is at least
\[
 (1-B^2/4)^2-B^2\{.007+.40[2(1.016)(1.108)+.125]^2/32\}>.963 .
\]
We use just
\[
 \boxed{\quad .19\kappa+.016\le .25-.4\gamma+(\gamma-X)-v/(4D).\quad} \tag{271.5}
\]

If \(\kappa=k\), insert (271.3) on the right with the .0751 improved to .0811 by R270's last sentence. The result decreases with \(\gamma\) (the positive slope contribution is \(<.337\) using \(\rho\le.667,\ p_0<.0422\)). Put \(\gamma=\gamma_-\) so \(V=g^2B^2+em^2\), and \(P\le(.01772+.02443z)\beta\gamma_-<.035\). We obtain the contradiction
\[
 .19k+.016\le .25-.4\gamma_-+A(\gamma_-,k)+C_0^2/[8(.0811-.035)].
\]
The right is convex with endpoint values \(<.1385,.1957\) versus \(.1414,.206\).

If \(\gamma=G_*\), first discard the last saving in (271.4). Using (271.5), \(\lambda\le.60\), \(\sqrt{\lambda/2}\le.548\), and \(P_0-.0751\le.0015z\) gives
\[
 .19\kappa\le .234-.4G_*+A_0+.0009z+.548 C_0<.19(.45+.27z)
\]
by endpoints. Thus the saving is at least \((.026+.022z)(.21+.07z)\).
Now T223.2 gives \(X\le\sqrt{G_*/2}-(\lambda-G_*/2)^2/(G_*\sqrt{G_*/2})\). Tangent the right of (271.4) at \(\lambda=G_*/2\); its slope has magnitude below .052, so completion costs \(<.0005\). Use \(\sqrt{G_*/2}<.593+.121z,\ \sqrt{G_*}/2<.420+.086z\) by squaring. This yields
\[
 G_*\le .593+.121z+A_0+(P_0-.0751)G_*/2+C_0(.420+.086z)
            +.0005-(.026+.022z)(.21+.07z).
\]
The difference left minus right is concave, with endpoints above .00265 and .00168. This contradiction proves \(z=0\).

At \(z=0\), (271.4) without the saving also holds for \(\gamma<G_*\) by monotonicity. Its right side is at most .1209 by completion in \(\sqrt\lambda\). If \(\gamma\ge.66\), (271.5) gives \(\kappa<.48\). Hence the size fraction from §1 is below .34 by substituting \((\gamma_0,k)=(.66,.66)\) or \((.70,.48)\), giving .33370 or .33849 as upper bounds respectively. T225 gives \(\lambda\le(1+B^2/8)/4+\gamma-X\); for \(\lambda\ge.37\) the resulting upper estimate is decreasing and already below .36041 at .37. Finally S28 §1 gives \(m_{\rm norm}^2\ge 1-B^2[1+D(2\lambda+t/.9375)]\) for \(m_{\rm norm}=E\sqrt q\). With \(t\le.85\) on entry (or T269's first bound at \(\gamma\le .70\)), this exceeds \(.94^2\). T269 at .69 now gives an upper expression below .68274, proving (271.1).