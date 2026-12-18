# R273. Reflect the normal before estimating its gradient

**Conditional on R272, with \(y\ge.78\)** (e.g. T270's last row). Keep \(.22\le b\le B=.25,\ g=.49\) and the notation of R267, G302, R270. For \(r_\pm=I[(x-gb)(x-a)_\pm^2]/(bD)\), \(r=r_++r_-\), \(V=\operatorname{Sym}G,\ f=\nu^\top V\nu\),
\[
 \boxed{\quad W:=\|\nabla f\|_2/\sqrt D
     <.080+.75r_++.35r_-+.31D.\quad}                              \tag{273.1}
\]

Here is the idea. The estimate \(\|L_0\Pi V\nu\|\le \|L_0\||V\nu|\) loses the weak projection, while replacing \(\Pi V\nu\) by \(V\nu\) creates a new error involving f itself. Use instead the orthogonal reflection \(R_\nu=I-2\nu\nu^\top\):
\[
  2\|L_0\Pi V\nu\|_2
 \le \|L_0 V\nu\|_2+\|L_0 R_\nu V\nu\|_2
 \le \|L_0 V\nu\|_2+\|L_0\|\|V\nu\|_2 .
\]
One term still sees the fourth spectral moment, but neither term needs a separate scalar pressure price.

## 1. Aperture and translated atom

R272 implies \(D\le.24,\gamma\le.61,\kappa\le.46\).
By (272.1)–(272.2) combined at \(z=0\),
\[
 \gamma-X<.080-.097(.61-\gamma)
\]
since the supremum in \(\lambda\) adds only \(.0081^2/(8(.0854))\) before division by \(1-\theta\). Put
\(e=.02875,\ l=gB=.1225,\ h=(\|U\|-a)_+,\ \rho=B+h\).
We have \(c=b^2D\kappa\le eD,\ \gamma\ge .49-1.51 e+r>.44658+r\). Hence \(\lambda>.085\), since otherwise T223.2 gives
\[
 X\le\sqrt{.17(1-.085/\gamma)}<.903\gamma-.02083
\]
by comparison at .44658 and differentiation. Also
\[
 \kappa+\gamma-\lambda
 \le .46+(.225+.080-.097(.61)-.46(.235))/(.3775-.097)-.085
 <.867
\]
by (272.2). In particular \(b\sqrt{\kappa+\gamma-\lambda}<.233\).

Use R272 §1 at \(z=0\) for \(h\le.153,\ K=1.07\ge\|\Sigma^{-1}\|,\ T=1.016\ge\|\Sigma\|,\ b\|F^{-1}\|\le2.071\). The point of the weak split is that the **strong side alone** pays
\[
                 r_+\ge .415h+(.110+2.94h)h^2/D.                  \tag{273.2}
\]
Indeed in the R260 translated cubic retain only \(x>a\). This can only increase the first moment \(I[(x-gb)(x-a)]\) and decrease the zeroth \(I[x-gb]\). Translate by \(a\omega,\ \omega=.45h\), and retain the top atom if \(h>0\):
\[
 r_+\ge 2(g-e)(.45)h+
 \left[\frac{(h+.29B)(1-.45B)^2}{BK}-.51(.45)^2\right]\frac{h^2}D.
\]
Here use \(y-g\ge.29\), and \(b\le B\) after division by b, as in R267.

## 2. Moment pair

Put \(C_0=N-F\Sigma^{-1}F,\ B_0=F\Sigma^{-1},\ L_0=M(I-N)^{-1}\). The R260–267 estimates, with \(\|N\|\le T\rho^2+c<.172\), are
\[
\begin{gathered}
 \|B_0-U\|\le.11c,\quad \|L_0-B_0\|\le Bc/.828,\quad
 |G-G^\top|\le(.48+2.071/b)c,\\
 \|G\|\le\max(.51 b,h)+.242D,\qquad
 \operatorname{osc}V\le.128+h+.245D .
\end{gathered}
\]
Use \(TK\rho/4<.11,\ T^2K^2\rho<.48\) in the two Sylvester estimates.

For the second and fourth moments use
\[
\begin{split}
 E|V\nu|^2/D&\le N_*:=N_0+N_+r_++N_-r_-+.0062D,\\
 E|B_0G\nu|^2/D&\le X_*:=X_0+Y_+r_++Y_-r_-+Z D,
\end{split}
\]
where, with \(j=.153,\ \rho_+=\rho,\ \rho_-=B\),
\[
\begin{aligned}
 N_0&=l^2+.000036+.014375h+.08625h^2,\quad N_\pm=B(\rho_\pm+l),\\
 X_0&=l^4+2h\rho^3 e+(\rho+.0008)^2e j^2,\qquad
 Y_\pm=N_\pm(\rho_\pm^2+l^2),\\
 Z&=K^2T\rho^2(1+2j\rho T)e^2+(\rho+.0008)^2e(.242)(2j+.242(.24)).
\end{aligned}                                                     \tag{273.3}
\]
These are the same expansions as R267 §§1–2, now using \(\rho_\pm\) as the divided-difference endpoints of \(x^2,x^4\) separately. In the second moment use
\(2h\rho e+(.02B^2+h^2)e\) from the mixed term and the \(C_0\) term after retaining \(-(gb)^2c\). Include the skew square (by \(GN\) symmetric) rather than discarding it; the total coefficient of D is at most
\[
 e(.242)(2j+.242(.24))+Ke^2+.172(.48 B+2.071)^2(.46 B)^2/4<.0062 .
\]
For the fourth moment use \(\|U-aI\|\le j\), \(.11c\le.0008\) in (267.4); no sign or matrix order is changed.

Since \(r<.164\), \(\sqrt{N_*}<.206\). The reflection argument, \(E|A-L_0\Pi|^2\le(\kappa+\gamma-\lambda)b^2D\) and spectral midpoint on this residual alone give
\[
 W\le \rho\sqrt{N_*}+\sqrt{X_*}+.135\rho^2\sqrt D+.005D+
                 .233(.128+h+.245D).
\]
Indeed the change \(L_0\to B_0\) in both terms and \(B_0\to U\) in the norm together cost at most
\([2B/.828+.11]e(.206)D<.005D\). The one half-skew in \(B_0(V-G)\nu\) costs at most
\[
 (\rho+.0008)\rho\sqrt{T+.46(.24)}(.48 B+2.071)(.46 B)\sqrt D/2
 <.135\rho^2\sqrt D.
\]

## 3. A single scalar comparison

Use \(\rho\sqrt{N_*}\le\rho^2/4+N_*\),
\(2\sqrt{X_*}\le H+X_*/H,\ H=.016+.205h\), and
\(.135\rho^2\sqrt D\le.045D+.10125\rho^4\).
The target minus this upper bound, multiplied by H, is
\(C+A r_++A_-r_-+P D\), with
\[
\begin{aligned}
 C&=[.080-.233(.128+h)-.10125\rho^4-\rho^2/4-N_0]H-(H^2+X_0)/2,\\
 A&=(.75-N_+)H-Y_+/2,\quad A_-=(.35-N_-)H-Y_-/2,\\
 P&=(.31-.233(.245)-.005-.045-.0062)H-Z/2 .
\end{aligned}
\]
Both A and P are concave, with minima above .00690 and .00303; \(A_-\) increases from a positive value. By (273.2) and AM–GM the last task is
\[
 J+2h\sqrt{AP(.110+2.94h)}>0,\qquad J=C+.415hA .
\]
J has negative nonconstant coefficients and \(J(.01)>.00000515\). For \(h\ge.01\) the polynomial
\(4h^2AP(.110+2.94h)-J^2\)
has ascending coefficient signs \(-+++++-----\), with values above \(1.47\cdot10^{-9}\) and \(8.9\cdot10^{-7}\) at .01 and .153. Thus it stays positive between them by the two-sign rule (it has a root in \((0,.01)\) and another above .153). This proves (273.1).