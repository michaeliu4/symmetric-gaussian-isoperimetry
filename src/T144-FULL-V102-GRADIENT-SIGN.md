# T144. Full gradient sign for the V102 support blend

Under V102 (its stated V101 low trial with .0065, quadratic blend, cost 2.4, and modified angular hinge with quadratic continuation), the **first** sign of (102.3) holds without any angle cap. This is a differential pointwise result, a.e. in the compact smooth convex setting of T133, T142, V102. It uses the T142 height bound \(\ell^2=d/U^2\le1.578\), \(a=1/U\le b\le.065\), and V100–101 bounds on D under the listed V102 knot hypotheses. It does not prove V102's scalar sign or a theorem for other pressures.

## 1. Support and angular coordinates

Write \(s=|A|,\alpha=A/s,\ p=\max\alpha_j,\ x=\sum\alpha_j^3,\ z=a\sum\alpha_j\), where here p denotes the principal ratio, **not** u/U. Set \(K=|\nabla A|^2-|\nabla s|^2\). We need
\[
 {\cal H}+[P/s+2.4z(.93-z)_+-.0185]K+P_s|\nabla s|^2
  +P_z\nabla s\cdot\nabla z+P_x\nabla s\cdot\nabla x+
   2.4{\bf1}_{z<.93}s^2|\nabla z|^2\ge
 |\nabla f|^2+\left(1+\frac{bsp}{1-b\min(4,sp)}\right)|\nabla h|^2.                 \tag{144.1}
\]
For \(z\ge.93\), V102 §1 gives \(p<.711,\ x<.38\), and G142 applies unchanged (all hinge arguments then below .725), with the following precision on the clipping. The strength required by Young in V94's derivative term is \(1+b t/(1-b\min(4,t))\) at \(t=\kappa_i\), not just the capped reciprocal above 4. The estimate in G142 already covers it: for \(t\ge4\), \(1+.065t/.74-1.06\le(1.06\cdot.065t-.06)/.74\). This is exactly the monomial upper envelope used by G142 (and the analogous V100–101 small-angle bounds). This modification is only in the derivative terms; the zeroth-order denominator remains clipped. For \(z<.93\) use
\[
 \beta=(z-.065)_+/.865,\quad r=\beta^2,\quad
 \omega=2.4z(.93-z),\quad
 (h,f,P)=r(h_L,f_L,P_L)+(1-r)(h_H,f_H,P_H),
\]
with precisely V102's trials. The clipped functions are locally Lipschitz. At a threshold use either a.e. chain rule along the level set; derivatives of a scalar vanish a.e. on any single level. In spectral Hessian terms use the divided-difference chain rule of G141 with a.e. ordered representatives, taking either side of the second derivative at the two hinge thresholds. A repeated eigenvalue on a positive-measure tie block has scalar diagonal derivative on that block a.e.; in particular there is no ambiguity from nonzero off-diagonal derivatives there.

Below, normalize each nontrivial Codazzi block by \(\partial_i s=1\), and write
\[
 t=\alpha_i,\quad v_j=\nabla_i A_{jj},\quad \alpha\cdot v=1,\quad
 K_i=3\sum v_j^2-2v_i^2-1,\qquad l=s\partial_i z=a\sum v_j-z.
\]
Distinct triples have no scalar gradients. Their hinge contribution is at least \(-\nu Q K_{\rm triples}\) with
\[
 \nu=\min(1,s),\quad g(y)=F'(y)=28(y-.47)_+^4\ (y\le.725),\qquad
 g(y)=g(.725)(y/.725)^2\ (y\ge.725),\qquad Q=\sum \alpha_j g(\alpha_j).
\]
In fact, writing \(D_j=v_j-\alpha_j,\ \rho=s\nu'/\nu\in[0,1]\), G141's block formula gives
\[
 {\cal H}_i/\nu=-QK_i+\sum_j[g'(\alpha_j)D_j^2+\rho g(\alpha_j)D_j]
  +2\sum_{j\ne i}B(t,\alpha_j)v_j^2,\qquad
 B(t,y)=\frac{g(t)-g(y)}{t-y}.
\]
A useful gain is the **sum** lower bound
\(B(t,y)\ge g(t)/t+g(y)/y\), since \(g(y)/y^2\) is nondecreasing (zero conventions). For \(j\ne i\), completing squares with the second term at \(y=\alpha_j\) pays
\[
 yg(y)\left[2-\frac{(4+\rho)^2}{4(2+y g'(y)/g(y))}\right].
\]
With the first term, \(\sum_{j\ne i}v_j^2\ge(1-t^2-tD_i)^2/(1-t^2)\) pays for i
\[
 tg(t)\left[\frac{2(1-t^2)}{t^2}-
  \frac{(4-\rho)^2}{4(tg'(t)/g(t)+2t^2/(1-t^2))}\right].
\]
A zero hinge costs nothing. On \(y\le.725\), \(yg'/g\ge4(.725)/.255\) for \(g>0\); both brackets exceed 1.50 (the i minimum uses \(t=.725\), by rewriting the worst bound with ratio \(w=tg'/g\) as \(2(1-t^2)w/[t^2(w+2t^2/(1-t^2))]\)). Above .725 the lower bounds are .4375 and \(2(1-t^2)^2/t^2\), respectively. Thus
\[
                   {\cal H}_i\ge \nu Q(J-K_i),                       \tag{144.2}
\]
using J in the table below. By continuity the unnormalized estimate is \(\nu Q(J|\partial_i s|^2-K_i)\), including zero singleton gradient.

## 2. The coupled Codazzi lower tangent

For \(z\le.065\), the blend is pure H, \(P_H/s-.0185-\nu Q>0\) since \(Q\le.226\) and \(P_H/s\ge.4489\). Moreover
\(P_H'\ge f_H'^2+h_H'^2/[1-b\min(4,sp)]\):
up to 2 use \(.075>.25^2/.87\); thereafter equality. This proves (144.1) there. Below take \(z=.065+.865\beta,\ \beta>0\).

Write \(d_j=\alpha_j(\alpha_j-x)\), so \(s\partial_i x=3d\cdot v\); the vector d is unrelated to dimension d above. For
\(\theta=P/s-.0185+\omega-\nu Q>0\), the favorable joint block is
\[
          \theta K_i+r e\,d\cdot v,\quad
  e=3D'(x)\min(1,s^{-2})\ (x\le.10),\quad e=0\ (x>.10).
\]
We show
\[
     \theta K_i+r e\, d\cdot v
        \ge \theta(kr+2\beta c l)-r L,                               \tag{144.3}
\]
for constants c,k in the table. Here \(L=0\) except for row F, where
\[
           e_0=.27\min(1,s^{-2}),\qquad
           L=e_0(.111-.026rc)+.122 e_0^2 r .
\]
Use the first c,k for \(s<1.0015^{10}\) and the second for larger s. Rows A–E use \(x>.10\); F uses \(x\le.10\).
\[
\begin{array}{c|c|c|c|c|cc|cc}
 &r&p\le p_0&Q&J&c&k&c&k\\\hline
 A &[0,.70]&1&[0,.226]&0&.72&.850&.72&.850\\
 B &[.70,.90]&.810&[0,.123]&.36&.86&.927&.86&.927\\
 C &[.90,.958]&.745&[0,.098]&.437&1.4&.962&.85&.948\\
 D &[.958,1]&.680&[0,.091]&1.50&1.6&.947&.85&.987\\
 E &[.958,1]&.725&[.036,.091]&1.50&1.6&.923&.85&.935\\
 F &[0,1]&.465&0&0&1.3&1.206&.8&1.28
\end{array}
\]
Use D for \(p\le.68\), E otherwise. By V102 §1 and \(g(y)\le.226 y^2,\ Q\le.226x\), these Q upper bounds follow using \((z,p)\) replaced by \((.7886,.810),(.8856,.745),(.9116,.725)\) respectively in \(x\le p-(pz-a)^2/(1.578p-az)\) with \(a=.065\). This replacement is valid for the right side evaluated at the maximum p with \(p z\ge a\); it increases first in a up to the minimum of .065 and pz, then in p (derivative \(1-2zj+1.578 j^2\ge0\) for \(j=(pz-a)/(1.578p-az)\)), and decreases in z there. Row E also has \(Q\ge .68g(.68)>.036\). Row F has no hinge since \(p^3\le .10\).

To prove (144.3), complete squares in v against the extra linear form \(-2\eta\theta l,\ \eta=\beta c\), under \(\sum\alpha_jv_j=1\). The inverse metric is \(\operatorname{diag}(1+2{\bf1}_{i=j})/3\). For \(e=0\) this gives
\[
  K_i-2\eta l\ge \frac{3}{1+2t^2}\left(1-\frac{\eta(z+2at)}3\right)^2+
         2\eta z-1-\frac{\eta^2}{3}(\ell^2+2a^2)\ \ge\ kr.            \tag{144.4}
\]
The last inequality replaces \(a\) by .065, \(\ell^2\) by 1.578 and t by its row upper bound (the squared parenthesis is positive). In rows A,B,C respectively take the sharper t upper bounds \(T=1-.237r,\ .810-.28(r-.70),\ .745-.34(r-.90)\), otherwise take \(T=p_0\). These follow from \(z\le at+\sqrt{(\ell^2-a^2)(1-t^2)}\). In A, \(1-t^2\ge .865^2r/1.578\); in B,C and to get .725 in D/E, check \((z-.065T)^2>(1.578-.065^2)(1-T^2)\) and \(zT>.065\). For these checks and (144.4) respectively, the polynomials just displayed (difference of sides) and
\[
 3[1-\eta(z+.13T)/3]^2+(1+2T^2)[2\eta z-1-1.58645\eta^2/3-kr]
\]
have Bernstein coefficients \(>.0005\) at ordinary degree in \(\beta\), after removing \(\beta^2\) in A's second polynomial. Use \([0,.837],[.8366,.9487],[.94868,.97878],[.97877,1],[.97877,1],[0,1]\) for A–F.

For F the completion gives in addition
\[
 r e\left[\frac{2(1-\eta z/3)t d_i}{1+2t^2}
  +\frac{2\eta a d_i}{3(1+2t^2)}
  +\frac{\eta(a-xz)}{3}\right]
 -\frac{r^2 e^2}{12\theta}
       \left[|d|^2+\frac{2d_i^2}{1+2t^2}\right].
\]
Here \(|d|^2\le x^{4/3}-x^2\le.03642\) and \(-.0025\le d_i\le t^2(1-t^2)\) since \(x\ge t^3\). Thus the second bracket is \(<.077\), and \(\theta\ge.053\) by §3. The first bracket has absolute value at most \(.111-.026rc\). Indeed \(a\le xz\), so the upper bound is
\(.11004(1-\eta z/3)+.00513\eta\), by substitution of \(t=.465\) in the two increasing upper envelopes. Substituting \(z=.065+.865\beta,\eta=c\beta,\ c\le1.3\) gives the desired comparison by completing one quadratic. The negative part is at most \(.0025+.00015+1.3\cdot.093/3<.044\). This proves (144.3).

## 3. Radial matrices

Use \(Y_L=P_L/s,\ Y_H=P_H/s,\ d_0=1-.065sp_0\ \text{for }s\le4,\ 1/d_0=1+.065s/.74\ \text{for }s>4,\ h_s=r h_L'+(1-r)h_H'\) and similarly \(f_s\). Replace the gradient weight on h in (144.1) by \(1/d_0\) (an upper bound) before expanding. Set \(h_\Delta=(h_L-h_H)/s,\ f_\Delta=(f_L-f_H)/s\), \(\theta=rY_L+(1-r)Y_H-.0185+\omega-\nu Q\).
After using (144.2)–(144.3), dropping the nonnegative \((1-r)(P_H'-f_H'^2-h_H'^2/d_0)\), and using \(r\le1\) on \(\nu QJ\), the block is bounded below by \(r(A+B l/\beta+C(l/\beta)^2)\), where
\[
\begin{split}
 A={}&P_L'-f_L'^2-h_L'^2/d_0+
   (1-r)[(f_L'-f_H')^2+(h_L'-h_H')^2/d_0]+k\theta+\nu QJ-L,\\
 B={}&(2/.865)[Y_L-Y_H-2f_s f_\Delta-2h_s h_\Delta/d_0]+2c\theta,\\
 C={}&2.4-r(2/.865)^2[f_\Delta^2+h_\Delta^2/d_0].
\end{split}
\]

It suffices to check \(\theta>0,\ C>0,\ 4AC-B^2>0\). These are matrix positivity tests, hence by convexity check the endpoints of Q and D, using \([-.010,.002]\) in A–E and \([-.0115,.003]\) in F by V100. (The upper argument of \(D\) is clipped at .10.) In \((r,\omega)\) the matrix is also affine: an important reason to scale \(l\) by \(\beta\). The function
\(\omega=2.076(.065+.865\sqrt r)(1-\sqrt r)\)
is concave, bounded by \(.966(1-r)\). Thus check the two row endpoints in r, each with \(\omega=.966(1-r)\) or its lower chord value taken as
\[
 \begin{array}{c|ccccc}
 r&0&.70&.90&.958&1\\
 \omega_{\rm low}&.1348&.267&.094&.040&0
 \end{array}
\]
(respective pointwise lower bounds by squaring once). This procedure simultaneously proves the \(\theta\) bounds used in §2; there is no use of those bounds in defining \(\theta\).

Here are reproducible univariate sign details for the endpoint matrices. Use ascending intervals in s cut at \(1,1.0015^{10},2,4\); on the first use s as variable; on later intervals use \(w=s^{-1/20}\) on enclosing ranges \([.99925,1],[.9659,.99926],[.9330,.9660],[0,.9331]\). Clear one positive factor \(d\) in each matrix entry: \(d=d_0\) in the first interval, \(d=w^{20}-.065p_0\) in the three middle intervals, and \(d=.74\) in the last (in the last interval multiply the nonconstant \(1/d_0\) by .74 to get \(.74+.065w^{-20}\); the negative power cancels against the squared h derivatives or differences). For \(s\ge1\) the L formulas with \(j=f_L'\) are particularly short:
\[
\begin{split}
Y_L={}&(1-.905^2)w^{36}
 +\frac{1.06(.75\cdot .905)^2}{1.7}(w^{36}-w^{70})
 +\frac{j^2+.0065}{1.8}(1-w^{36})
 -\frac{j^2-.22^2}{1.8}(1.0015^{18}-1)w^{36}+D w^{40},\\
P_L'={}&1.06 h_L'^2+j^2+.0065-.8Y_L-.2Dw^{40},\qquad
 h_L'=-.75\cdot.905 w^{35}.
\end{split}
\]
Across the vertex tests the lower bounds for \(\theta,dC\) are .0304 and .406, with \(\theta\ge .053\) on F alone. Lower bounds for \(d^2(4AC-B^2)\) are, in row and interval order,
\[
\begin{array}{c|ccccc}
 A&1.29&1.22&.128&.0304&.487\\
 B&.417&.360&.0744&.0191&.267\\
 C&.0894&.0322&.0212&.0062&.0657\\
 D&.0853&.0282&.0275&.0086&.110\\
 E&.0930&.0134&.0479&.0125&.165\\
 F&.0450&.0485&.1317&.0319&.357
\end{array}
\]
Each is obtained by ordinary polynomial expansion: for polynomial f at its collected degree n take the minimum over j of
\([t^j](1+t)^n f((u+vt)/(1+t))/\binom nj\)
on the specified interval \([u,v]\). Degrees are at most 6,190,190,190,150 respectively for the determinant. A companion exact rational replay is supplied. Thus all the quadratic forms are nonnegative, proving (144.1), including unnormalized zero-gradient blocks by homogeneity and continuity.
