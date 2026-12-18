# G149. All-angle pressure comparison: diffuse junction

Assume the hypotheses of G148 and the nodal condition
\[
 Z_z=Y_z(S(z))\le1 \quad(z=j^{-1/2},\ j\ge1),
\]
where \(Y_z\) uses the single real power \(\psi(szt)^{1/z^2}\). We construct the shift \(\pi(x)\) required by G147 so (147.1) also holds on \(0<x\le .012\). No optimizing knot is required.

## 1. Angular input and exact matching

Write \(A=4/(\sqrt{1+s^2}(\sqrt{1+s^2}+\sqrt2))\) for the scalar reference (not the shape tensor). Use R166's \(\widetilde H(s,x)\) with the adjacent integer nodes to x. Then R166 and R182 give
\[
\begin{split}
 4(1-Y)&\ge \delta\widetilde H+W G,\\
 |\widetilde H-A|&\le .00035,\quad
 |\partial_s(\widetilde H-A)|\le .0005,\quad
 |\widetilde H(S,x)-A(S)|\le .00003,\quad
 |\partial_x\widetilde H(S,x)|\le .00214.
\end{split}
\]
Here \(S=S(x)\) and the last partial holds at fixed radius, with one-sided values allowed. In R166 the height term \(4\overline{1-Z}\) is simply discarded. The only knot inputs to that proof besides the nodal condition are the kernel and divided-difference bounds, supplied with slack by R182 (use \(Z\in[.99,1.02]\), \(Z'\ge-.172z\), \(\gamma=b\), and R160's double contact). The V97 §3 price works at \(C\le.57\); no angular price beyond \(s=2\) is needed.

Define \(f_c\) to coincide with f through \(1+\lambda\), then continue at slope .215. Thus \(f_c\) has .39-Lipschitz derivative since \(0\le g'\le.90\) on the left. Put \(g_c=f_c^2,\ L_c=(f_c(s)-f(S))/(s-S)\) with derivative interpretation. Then \(|L_c|\le .215,\ |\partial_s L_c|\le .20\). In \(F_{B,c}\) use \(f_c\) in place of f, which leaves \(f_*\) unchanged. Since \(\delta=(s-S)(s+1/S)\), exactly
\[
\begin{split}
 F_{B,c}(s)&=F_B(S)+\delta\left[g_c(s)-e^2+\epsilon_F(s,x)\right],\\
 \epsilon_F&=e^2-f_*^2+
 \frac{-bx[g_c(s)-f_*^2+S(f_c(s)+f(S))L_c]+2Bf_*L_c}{s+1/S}.
\end{split}
\]
Also \(F_B(S)\ge0\) by V94's test \(B\,\operatorname{Lip}(f)\le2\sqrt{1-B}\inf f\). Now set
\[
 J=\widetilde H-h^2/d_4(sx)-sP_1+f^2-e^2+\epsilon_F,\qquad
 \pi(x)=J(S,x)/S \quad (x\le .012);
\]
freeze \(\pi\) above .012. The terms in \(J(S,x)\) after \(-SP_1(S)\) sum to \(F'_B(S)/(2S+bx)\). This is the exact derivative match despite the delay in the right spline.

For clarity, \(S\ge.999994,\ |S'|\le.0005\), and at this point
\[
 |A(S)-1|\le.0000047,\quad |h^2/d_4(Sx)-.93^2|\le.0000162,\quad
 |SP_1(S)-.1351|\le.0000029,\quad |F'_B(S)|\le.0000073 .
\]
The last uses
\(F'_B=2s(f^2-f_*^2)+2f'[(s^2-1)f+Bf_*]\) and \(|S-\sqrt{1-B}|\le.000006\).
Thus \(|\pi|\le .00006\). For the total x derivatives at \(s=S(x)\) the four summands \(\widetilde H,\ h^2/d_4,\ sP_1,\ F'_B/(2S+bx)\) have derivative bounds
\(.00214+.00038,\ .00135,\ .00022,\ .00028\), respectively, using
\(|A'|\le.751,\ |F''_B|\le1.06\) on \([.999994,1]\). Hence \(|\pi'|\le.0081\). The multiplier is continuous at the angle junctions by the definition of interpolation; uniform derivative bounds give Lipschitz extension to zero.

## 2. The two radial differences

Let \(T=A+f^2-e^2-h^2-sP_0\) use the delayed splines. The shift error satisfies the global bound
\[
 \left|\partial_s\left[J-T-s\pi\right]\right|\le .0014
 \qquad (x\le.012).
\]
Indeed the five respective bounds are .0005 from R182, .00006 on \(h^2(1/d_4(sx)-1)\) after differentiation (\(s|h'|\le.611\)), .00057 on the derivative of \(s(P_1-P_0)\) by G147 and \(s^2h'^2\le .374\), .00006 from \(\pi\), and .000067 on \(\partial_s\epsilon_F\). For the last one, divide once by \(s+1/S\ge1+s\) and use \(|f_c|\le.607(1+s)\) with the bounds on \(L_c,L_c'\) above and \(bx\le .000012\); explicitly the contribution is no larger than
\[
 .000012[2(.607)(.215)+.215^2+2(.607)(.20)+2(.607)^2+2(.607)(.215)]
   +.00000608\cdot.607(.20+.215).
\]

The reference secant satisfies
\[
 \frac{T(s)-T(S)}{s-S}\ge
  \begin{cases}.0078,&0<s\le1.15,\\ .00305,&s>1.15.\end{cases}
\]
On the left \(T=\bar T\). On \([.9999,1]\), \(T'(1^-)=.009685\) and \(|T''|<10\) directly by differentiation (use \(|A''|<2\)), hence \(T'\ge.00868\), and \(|T(S)|<.000000065\). For \(s\le.9999\) use \(\bar T(s)\le-.008(1-s)\) from G148; indeed \(.008(1-s)-.010685(1-S)\ge .0078(S-s)\) there. On the right use G148's m and G147's lower bound \(T-\bar T\ge-.00018(s-1)\); combine the left and right secants at 1.

## 3. End of comparison

The margin over \(WG\) on the left of (147.1) is at least
\[
 \delta[J(s,x)-s\pi(x)]-bxs(f^2-g_c)_+ .
\]
Indeed this is equality in the scalar replacement of \(F_B\) except for the discarded \(F_B(S)\), and \(2Bf_*(f-f_c)\ge0\). Since \(J(S,x)=S\pi(x)\), the first term pays \((.0078-.0014)\mathcal D\) or \((.00305-.0014)\mathcal D\) on the two sectors, respectively. The second vanishes through \(1+\lambda\). For \(s>1+\lambda,\ y=s-1\),
\[
 f^2-g_c\le.476s(y-\lambda),\qquad
 \frac{bxs(f^2-g_c)}{\mathcal D}
   \le .476\cdot .000012\left(\tfrac12+y\right)(y-\lambda)/y^2 ,
\]
using \(s^2/(1+s)\le.5+y\). This is below .0025 by \((y-\lambda)/y^2\le1/(4\lambda)\), and below .00005 on \(s>1.15\). Thus the .0005 required in (147.1) remains on both sectors, including \(s=S\) by continuity of the underlying comparisons. This completes the comparison together with G148.