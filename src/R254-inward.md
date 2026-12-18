# R254-inward. One dilation and a translated cubic, through .15

Assume the smooth compact positive T133 contact of R253-ray-cost through \(0<b\le .15\), \(k\ge45\), and its inputs (in particular S-OPTION-12/13, T256a, T257). Use the pressure-independent identities of R251-contraction and R246-affine-center, not their smaller-pressure conclusions. We prove
\[
 \boxed{\quad D<.16,\qquad t<.583,\qquad
 \gamma<.555,\qquad \lambda<.279,\qquad c<\epsilon .\quad}       \tag{254.1}
\]
In particular Transport T256 gives \(y>.841\). This provides entry; the final weak-axis exclusion is separate.

Take the **least** \(z\in[0,1]\) such that
\[
 D\le d_z=.16(1+z),\quad c/\epsilon\le1+z,\quad t\le t_z=.583+.073z,\quad
 \gamma\le\gamma_z=.555+.086z+.051z^2,\quad
 \lambda\le\lambda_z=.279+.071z+.066z^2 .
\]
At one all the bounds hold by S-OPTION-13. We prove that all five inequalities are strict at this same z, forcing it to be zero. The point is that a translated spectral moment controls every direction at once, with no rank selection and no chain of entry rows. We retain hand checks for the few polynomials used to show inwardness.

## 1. The scalar size face and a single translated cubic

Use R251's notation
\(I(f)=\operatorname{tr}\Sigma f(U),\ U=\Sigma^{-1/2}F\Sigma^{-1/2}\),
\(C_0=N-F\Sigma^{-1}F,\ c=\operatorname{tr} C_0\).
Write
\[
 b_*=.15,\quad g=.496,\quad e=b_*^2(1+z),\quad
 r=\gamma_z-g+1.504 e,\quad R_z=g+.525\gamma_z.
\]
Thus \(U\succeq gbI\) by R253, \(c\le eD\), and
\[
 \delta=I((u-gb)(u-a)^2)/(bD)\le\gamma-g+1.504e\le r,\quad
 \delta\ge(g-e)^2D/[1-g-(g+.525\gamma)D].
\]
Here u is a spectral variable. Consequently
\[
 D\le\frac{(1-g)r}{(g-e)^2+R_z r}<d_z .
\]
Indeed the first bound increases up to \(\gamma_z\) since \((g-e)^2>.525r^2\). For the second, expanding \(d_z[(g-e)^2+R_zr]-(1-g)r\) at \(w=z-1/2\) gives coefficients in ascending order between
\[
 10^{-6}(304,1059,9324,11398,1646,218)
 \quad\hbox{and}\quad
 10^{-6}(305,1060,9325,11399,1647,219).
\]
The polynomial is positive since the last four terms total at least \(.00359w^2\) for \(|w|\le1/2\) (then use the quadratic discriminant).

Put \(\omega=.092+.155z\). We claim
\[
 I[(u-gb)(u-a-\omega a)^2]\le (1-g)b\omega^2 .                   \tag{254.2}
\]
In fact \(I(1)=(1+D)/a^2,\ I(u)=1/a,\ I(u^2)=1-c\). Divide the left by b and expand:
\[
 D\delta-2\omega(gD-yc)+\omega^2[y-g(1+D)]
 \le(1-g)\omega^2+D[r-2\omega(g-e)-R_z\omega^2].
\]
Use \(1-y>.525\gamma D\) and \(1-.525\omega^2>0\) when replacing \(\gamma\) by \(\gamma_z\). The negative of the bracket exceeds
\(.00094+.04564z-.03755z^2\).
This removes D from the budget of the high spectral endpoint.

## 2. Uniform operator estimates

Use the affine prices
\[
 \begin{split}
 P_0=.090+.098z,\quad K=1.070+.075z,\quad B_0=.091+.100z,\\
 H_0=.083+.020z,\qquad G_0=.122+.166z .
 \end{split}
\]
Then
\[
 \|U\|=\rho\le a+P_0,\quad \|\Sigma^{-1}\|\le K,\quad
 \|B_m\|=\|F\Sigma^{-1}-aI\|\le B_0,\quad
 \operatorname{Sym}G\succeq -H_0 I,\quad\|G\|\le G_0,\quad G=NF^{-1}-aI.
\]
All norms here are operator norms. To prove the first two, use
\(\|\Sigma^{-1}\|\le(1+\rho^2)/(1-c)\) and
\(K(1-e d_z)>1+(b_*+P_0)^2\), the latter by concavity and endpoints. Also
\[
 (P_0+b(y-g))(P_0-b y\omega)^2>(1-g)K b\omega^2.                \tag{254.3}
\]
After division by b the left decreases in b, and its logarithm is concave in \(y\in[.75,1]\) (T256a). At \(b=b_*\) and the two respective y endpoints the left minus right dominates
\(10^{-6}(128-90z-17z^2)\) and \(10^{-6}(276+100z-64z^2)\), by dropping positive cubics. In particular \(P_0>b\omega\). If \(\rho>a+P_0\), apply (254.2) to the top summand alone. This contradicts (254.3) because
\((x-gb)(x-a-\omega a)^2/(1+x^2)\)
increases for \(x\ge a+P_0\). The bounds follow in that order, with no initial K assumption.

We have \(\|\Sigma\|<1.006,\ F\succeq .493 b I\) by S-OPTION-12/13 and \(3-Q\le2+.0225(1+.13)\). The Sylvester and positive-contraction commutator argument of R249 gives
\[
 \|B_m-(U-aI)\|\le1.006K\rho c/4<.12c,
 \quad\operatorname{Sym}G\succeq
 -[(1-g)b+.12c+c/(8\cdot.493 b)]I
\]
(using the weak sign when c vanishes). Hence \(B_0\) suffices, and
\(H_0>(1-g)b_*+.12 e d_z+e d_z/(8\cdot.493 b_*)\)
by concavity and endpoints; for the actual b use \(c\le b^2(1+z)d_z\).

For G use R251 §2: subtract \(lI\) from \(\Sigma^{-1/2}C_0\Sigma^{-1/2}\), with \(l=Kc/2\), before Cauchy. With \(\alpha=.30\),
\[
 \|G\|^2\le1.006K(1+\alpha)
 \max_{gb\le u\le a+P_0}[(u-a+l/u)^2+l^2/(\alpha u^2)].
\]
The second derivative is positive since \(a/u\le1/g\), so it suffices to use endpoints. At these endpoints respectively, \(l/u\le L_1=.026+.085z,\ L_2=.0096+.018z\); use
\(Ke d_z/(2gb_*)\le L_1,\ Ke d_z/[2(P_0+.75 b_*)]\le L_2\)
by convexity or multiplication, and that \(b^2/(P_0+.75b)\) increases. Thus
\[
 \|G\|\le (1.184+.042z)\max\{\sqrt{\max(.0756^2,L_1^2)+L_1^2/\alpha},
                     \sqrt{(P_0+L_2)^2+L_2^2/\alpha}\}<G_0 .
\]
This is an increasing convex expression, with endpoints below .120 and .284. At the lower spectral endpoint the two terms in \(gb-a+l/(gb)\) have opposite signs, as required.

## 3. Uniform shell defect

Define
\[
 \begin{split}
 i&=g^2 b_*^2+(P_0+(1+g)b_*)b_* r,\\
 N_*&=i+eG_0^2,\qquad
 V_*=e(1+B_0^2+2b_* B_0)+N_*+b_*^2(g+r).
 \end{split}
\]
By R251 §3, \(E|G\nu|^2/D\le N_*,\ \operatorname{Var}(A-a\Pi)/D\le V_*\).
The key is that the mixed trace in \(E|G\nu|^2\) is paid by the same slack \(r-\delta\) which arises from expanding \(\Gamma/b\); in the U eigenbasis the diagonal weights of
\(\Sigma(\Sigma^{-1/2}C_0\Sigma^{-1/2})\) are nonnegative, and \(u(u-a)\le\rho(u-gb)\). This is exactly R251, with \(r\) in place of \(d_0\) and even a harmless replacement of i by \(N_*\) in the variance estimate.

Use the square of G297 (297.2) as in R251 §4. Now \(y\ge.75\), so the retained term \(y(\Lambda-v)/D\) is at least \(.375 b^2\lambda\). We get
\[
 X=y(\Xi+\Lambda-v)/D\ge\gamma-E(\lambda),\quad
 E(\ell)=N_*+M_*+.30H_0\gamma_z
              +\ell(G_0^2/1.50-.30H_0-.375 b_*^2),
\]
where
\[
 M_*=G_0(.374+.083z)\big[(1.062+.126z)(.4+.2z)(.217+.088z)
                                     +.15(.102+.059 z)\big].
\]
Indeed the mixed term is at most
\(G_0\sqrt{\lambda/2}(\sqrt{\gamma D V_*/.493}+.15\sqrt{N_*})\).
The affine factors in \(M_*\) respectively dominate
\(\sqrt{\lambda_z/2},\sqrt{\gamma_z/.493},\sqrt{d_z},\sqrt{V_*},\sqrt{N_*}\);
square to check. For the last two the squared-margin polynomials have nonpositive coefficients from degree two onward, so it suffices to test endpoints (gaps \(>.00029,>.00015\), respectively). To retain \(-.375 b_*^2\ell\) use monotonicity of
\[
 2b[(1-g)b+.12 b^2(1+z)d_z+b(1+z)d_z/(8\cdot.493)](\gamma_z-\ell)
                 -.375b^2\ell
\]
for \(0\le\ell\le\lambda_z\), since \(2(1-g)(\gamma_z-\lambda_z)>.375\lambda_z\). Then enlarge the bracket to \(H_0\).

Set \(\ell_-=.12-.06z\). In fact \(\lambda>\ell_-\). Otherwise
\(E(\lambda)\le\max(E(0),E(\ell_-))\le.029+.051z\)
by convexity and endpoints. But for \(G_-:=g-1.504e=.46216-.03384z\),
\[
 (\gamma-.029-.051z)^2>2\ell_-(1-\ell_-/\gamma)
\]
first at \(\gamma=G_-\), then by differentiation. To check the first sign multiply by \(G_-\); it dominates
\(.0045-.0056z+.0084z^2\)
by expansion, absorbing the negative cubic into the quadratic. This contradicts T223.2 since \(X^2\le2\lambda(1-\lambda/\gamma)\).

Thus
\[
 E(\lambda)\le\max(E(\ell_-),E(\lambda_z))
            <(\gamma_z-.5)/2 \le\lambda_z-.25071.                 \tag{254.4}
\]
Here are short hand checks of all E signs. All three polynomials have nonnegative coefficients. In order constant term, linear coefficient, sum of higher coefficients, upper bounds are
\[
 \begin{array}{c|ccc}
 0&.028973&.026207&.023576\\
 \ell_-&.026163&.030133&.023418\\
 \lambda_z&.022440&.030405&.032550
 \end{array}
\]
by direct multiplication. Bound the terms from degree two on by their sum times \(z^2\), and use \(0\le z^2\le z\) if needed.

## 4. Inwardness

By T246.1 or \(X\le\sqrt{\gamma/2}\le .25+\gamma/2\), (254.4) gives \(\gamma<\gamma_z\). The first term of T223.1 gives \(X^2\le(1+b_*^2/8)(\gamma-\lambda)\) as in R251. Consequently \(\lambda\le(1+b_*^2/8)/4+E(\lambda)<\lambda_z\): maximize \(X-X^2/(1+b_*^2/8)\). By T257,
\[
 t\le\sqrt{\gamma_z/2}\,[1+.125\sqrt{t_z}+.125^2 t_z/8]<t_z .
\]
For the last inequality replace \(\sqrt{t_z}\) by \(.764+.048z\) and \(.125^2/8\) by .002, then square; the margin starts above .0061 with linear coefficient above .0296 and total absolute higher coefficients below .0263.

Together with R253 and §1 no face can be active. By minimality, \(z=0\), proving (254.1). No sign computation depending on an unknown parameter, pressure grid, or discrete rank list occurs.