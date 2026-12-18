# G085. Eliminate effective ranks 17–22 from the prospective rank-four arc

Geometry's G82, using [G084](G084-CHI4-NEXT-ARC-CONTACT-APERTURE.md)'s aperture, [R092](R092-CHI4-RANK-INDEPENDENT-SHORT-SUPPORTS.md)'s lower supports, [R077](R077-RANK-FIVE-SIX-SEVEN-CIRCUMRADIUS.md) for the general coordinate quartic method, and [T090](T090-RANKS-FIVE-TO-SEVEN-DISK-CONTACTS-TO-TAU23.md) and [T094](T094-BALL-ARC-CONTACTS-RANKS-FIVE-TO-SEVEN-AT-0630.md) for the weak support and three-vertex sign geometry. It is a higher-rank exclusion only; effective ranks 5–16 are not excluded by this note.

The coordinator independently checked the pressure and short-radius apertures, all covariance quartics and longest-pole trace interfaces by exact rational arithmetic, the pressure interpolation, Taylor bounds, tensor-to-cubic transform, and reran the [Python/NumPy exact integer replay](G085-rational-sign-replay.py) (NumPy stores Python integers; no floating-point sign tests). The [output](G085-rational-sign-replay.out) reproduces all eleven rows, including the negative unused eta diagnostic. All asserted scalar margins pass; the smallest positive endpoint coefficient exceeds 2.0146e-5 and the relevant discriminant margin exceeds 1.2261e-7.

## G82. Excluding the upper six ranks of the χ₄ contact aperture

Within (81.1), **effective ranks 17 through 22 are impossible**, including the analogous pressure aperture at the lower mass knot. We use ordinary even volume stability, not the extension to additional free directions. This does not address ranks 5–16. The geometric mechanism couples the angle of the normal to the support, radial spread and pressure budget. A finite scalar sign check remains sizable; this is not a claim of a computation-free general argument.

Write \(n=d+1,\ u=x\cdot\nu,\ X=x-u\nu,\ G=|X|^2=t-u^2,\ t=r^2=|x|^2,\ H=u-b,\ q=|A|^2,\ U=Eu\), in the conventions of G77. By G81 and R27, \(b\) belongs to the following closed pressure strips. We use \(h\le u\le r\le R\); the last three columns give the inputs to the moment tests.
  
| n | \(b_0\) | \(b_1\) | h | R | \(b_*\) | \(y_*\) | \(U_*\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
|17|.42602|.437|2.50|20.7|.42602|.04212|3.680|
|17|.437|.448|2.40|19.7|.437|.04644|3.839|
|17|.448|.460|2.22|18.9|.448|.05076|3.987|
|17|.460|.4715|2.14|18.1|.460|.05515|4.129|
|18|.42347|.437|2.50|21.0|.42347|.04324|3.916|
|18|.437|.448|2.40|21.0|.42347|.04324|3.916|
|18|.448|.4589|2.22|21.0|.42347|.04324|3.916|
|19|.42112|.4473|2.40|21.3|.42112|.04413|4.146|
|20|.41894|.4365|2.50|21.7|.41894|.04472|4.367|
|21|.41692|.4265|2.55|22.2|.41692|.04499|4.576|
|22|.41503|.4171|2.55|22.7|.41503|.04494|4.772|

The lower supports are exactly R93 at \(P/m\le.895753\). In R71 replace \(y=\lambda_{\min}(E\nu\nu^\top)\) by \(y_*-z\) in
\[
 (2+y-nd y^2)^2-(3-2dy)^2(y^2+4y(1-y)/b_*^2).
\]
Its five ascending coefficients exceed \((.00006,18,520,2070,92000)\) simultaneously, so \(y>y_*\). Thus \(R^2\ge(n+1)/y_*\) gives the stated bound by longest-pole support. Also, putting \(a(s)=s^2/(1+2s)\), R71 yields
\[
 U\ge\frac{(n+2)b}{3-Eq}\ge \frac{(n+2)b}{2}[1-d a(y_*)-a(1-d y_*)]\ge U_* b/b_*.
\]
The S71 additional correction gives \(E[G-d(1-bu/2)]\le0\).

### Geometric transfer

Let \(L=r\rho_n(r)\), \(T=1-F_n(r)\), \(m_0=.60058488\), \(p=b-\delta\), \(Z=.537976+p(T-(1-m_0))\), where \(\delta\) is a row constant giving \(0\le p\le.52131\) for the strip. G81 and the explicit profile slope \(b_4(m_0)>.52131\) give \(P\le .537976-p(m-m_0)\). Thus radial projection yields \(E[(L-uZ)/L]\le0\).

Define \(\mathcal M(Y)=(1-bu+(1-n/t)u^2)Y-GY'/r\). With \(Y=Y_0-k(b-b_0)\), \(k,w,z\ge0,\ v(r)\ge0\), and \(\eta(r)\) **of either sign**, set
\[
\begin{aligned}
 C_K={}&L-u Z+\mathcal M(Y)+(4-u)\mathcal M(\eta)+KHG\eta\\
 &+L\{v[\ell uH^2-H]+u[(d-t+bu)v'/r+(G/t)(v''-v'/r)]\\
 &\qquad +w[G-d(1-bu/2)]+z[U_*b/b_*-u]\},\\
 \ell={}&\max\{1/d,(1-2K)/(d-1)\},\quad K\in\{0,1/(2d),1\}.
\end{aligned}
\]
Then \(E[\min_K C_K/L]\le0\). Indeed the radial part and moment corrections were just proved. Subtract the surface divergence of \((Y+(4-u)\eta)X/L\); \(\nabla u=AX\) yields the angular term with \(K=A(X,X)/(HG)\). Also \(Du=H-uq\) gives \(E[v(uq-H)+u Dv]=0\) by self-adjointness. The trace bound and Cauchy on the complement of X give \(q/H^2\ge\ell\) as in T90, with the first bound used directly for \(G=0\). After this replacement the angular expression is affine between successive knots, so the stated minimum suffices. We retain \(K=1\), even though most rows would not require it.

### Scalar sign and reproducibility

All row data are in the ROWS literal of G085-rational-sign-replay.py. Each row gives \(n,b_0,b_1,h\), then an integer vector divided by \(10^{14}\). Read the vector in ascending powers of \(s=4(r-4.5)/(r+4)\) as \(Y_0,\eta,v\) of degrees \(N,N,5\), followed by \(k,w,z,\delta\). Here N is 12 for the second through fourth rank-17 strips and 10 everywhere else. Check both pressure endpoints with the following correction:
\[
 C_K^*=C_K-\tfrac14(b_1-b_0)^2 u(k+L\ell v)-10^{-6}.
\]
Indeed \(u(k+L\ell v)\) is the nonnegative quadratic pressure coefficient; all other terms are affine in b. The final \(10^{-6}\) covers the approximation below.

For \(y=2,\ldots,23\) intersect \([y-1/2,y+1/2]\) with \([h,R]\), omit empty or point intersections and split the rest at their midpoints. For \(y\le12\), replace L and T by their degree-32 Taylor polynomials at y, using rounded initial values and the recurrences \(rL'=(n-r^2)L,\ rT'=-L\). Precisely take \(\alpha_n=1/(n-2)!!\) for even n, and \(\alpha_n=c_*/(n-2)!!\) for odd n with
\(c_*=.79788456080286535587989211986876373695171726233\).
Put \(e_i=(-y^2/2)^i/i!\); round the following two quantities to the nearest multiple of \(10^{-121}\):
\[
 \alpha_n y^n\sum_{i=0}^{560} e_i,\qquad
 1-\alpha_n y^n\sum_{i=0}^{560}\frac{e_i}{n+2i}.
\]
The absolute seed errors are below \(10^{-44}\) by the alternating remainder and \(|c_*-\sqrt{2/\pi}|<10^{-46}\). Since \(L(y)>10^{-30}\) throughout these seed indices (direct substitution), a coarser bound on relative L error from that absolute estimate alone would lose precision. Instead use that replacing \(\sqrt{2/\pi}\) scales the entire density by relative error \(<2\cdot10^{-46}\); the other errors are below \(10^{-120}\). Thus the recurrence simply scales the L Taylor polynomial and the nonconstant T terms with relative error \(<10^{-44}\). On the complex circle \(|r-y|=2\), \(|L(r)|=L(|r|)e^{(\mathrm{Im}\,r)^2}<3e^4\), and the corresponding density bound \(<e^4\) gives \(|T(r)|<1+2e^4\) along vertical segments. These use the real maxima at \(\sqrt n,\sqrt{n-1}\). Both Taylor errors on the half-unit interval are below \(10^{-17}\) by the geometric Cauchy remainder \(3e^4\cdot 4^{-33}/(1-1/4)\). For \(y\ge13\) put both polynomials equal to zero: at \(r\ge12.5\) one has \(L<5\cdot10^{-20}\) and \(T\le L/(r^2-d)\) by density log concavity. On the entire aperture \(|s|<3,\ |s'|<1,\ |s''|<1\); all listed coefficients have modulus \(<3\). In particular \(|v|<1100,\ |v'|<2200,\ |v''|<6000\) by the five-degree expansion. The total perturbation of the corrected expression is below \(10^{-6}\) by substitution. As throughout, neither L nor T is used in a denominator in this sign test.

Set \(J=(r+4)^{14}\) and \(B_i\) the degree-64 Bernstein coefficient on each half-cell \([l,q]\), namely
\(B_i(F)=\sum_{j=0}^i [z^j]F(l+(q-l)z)\binom{i}j/\binom{64}j\).
Then \(B_i(Jv)>.000015\,B_i(J)\). Radial multiplication by \(r^3J\) clears all denominators. Use
\[
 A+B\xi+C\xi^2+D\xi^3=
 \frac{B_i\!\left(r^3J(1+\xi)^3 C_K^*\left(r,\frac{h+r\xi}{1+\xi}\right)\right)}
 {B_i(r^3J)} .
\]
The displayed polynomials have radial degree \(\le64\). Binomial expansion over these rows gives simultaneously
\[
 A,D>.000020,\quad
 4AC^3+4B^3D-18ABCD+27A^2D^2-B^2C^2>10^{-7}
 \quad\text{whenever }\min(B,C)<0.
\]
The attached integer-rational replay prints those lower bounds per row in G085-rational-sign-replay.out. Its leading output column is the auxiliary diagnostic minimum for \(\eta\), unused and allowed to be negative. For the discriminant calculation flooring each coefficient after scaling by \(10^{24}\), it subtracts \(300(1+\max|\mathrm{scaled\ coefficient}|)^3\) as a bound on the total perturbation of this quartic. Thus the cubic is positive on \([0,\infty)\), either coefficientwise or by negative discriminant and positive endpoint signs, with \(u=r\) recovered from D. Radial Bernstein positivity followed by the Taylor and pressure margins gives \(C_K>0\) for every K, the contradiction.

The argument uses explicit low-degree scalar comparisons, not a search over shapes. It has not removed the need for the sizeable arithmetic sign check or given a conceptual formula for all higher branches.
