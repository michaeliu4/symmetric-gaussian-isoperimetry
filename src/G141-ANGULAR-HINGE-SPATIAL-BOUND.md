# G141. An angular hinge buys a V100-type gradient through x=.38

This is a **spatial lemma**, not a scalar solution. As in G139 use \(\alpha=A/s,\ s=|A|>0,\ x=\operatorname{tr}\alpha^3,\ K=|\nabla A|^2-|\nabla s|^2\) on a smooth compact convex Gaussian stationary chamber with \(H=u-b,\ 0<b\le .065\). It is inspired by Variations' cubic hinge. Set
\[
 r=.47,\quad F(t)=\tfrac{28}{5}(t-r)_+^5,\quad \Phi=\operatorname{tr} F(\alpha),\quad
 \nu(s)=\min(1,s),\quad N(s)=s^2\nu(s).
\]
Here \(\nu\) is a scalar weight, not the outer normal. Define the pointwise quadratic form
\[
 \mathcal H=N\nabla_A^2\Phi(\nabla A,\nabla A)+N'\nabla s\cdot\nabla\Phi .
\]
At \(s=1\) take either derivative convention. If \(x\le .38\), then for any \(\theta\ge .14\nu\)
\[
 \boxed{\quad\theta K+\mathcal H
 \ \ge\ \big[.88\min(\theta,.265\nu)+.46(\theta-.265\nu)_+\big]|\nabla s|^2 .\quad} \tag{141.1}
\]
The hinge is identically inactive for \(x\le .1\). The pressure payment on \(x>.1\) is
\[
 0\le b s^3\nu\sum_i a_i(a_i-x)F'(a_i)
 \ \le\ .0195s^3(x-.066)^2
 \ \le\ .056(x-.066)^2+.02(s-1)_+^4.                              \tag{141.2}
\]
If \(x\le .38\) globally, the expectation of the first expression after \(0\le\) equals \(E\mathcal H\) by the tangential Simons pairing in R167 or G139, applied to the homogeneous trace \(\Phi\); \(a_i\) denote the eigenvalues of \(\alpha\). This payment does not require reserving any V term. The statement does not establish a global x cutoff, nor pay V100's \(\Lambda\) remainder.

## Proof

By ordinary Codazzi \(K\ge[2(1-p^2)/(1+2p^2)]|\nabla s|^2\ge .46|\nabla s|^2\) since \(p=\max a_i\le .38^{1/3}<.725\). It suffices by affinity to divide by \(\nu\) and take \(h=\theta/\nu=.14,.265\). Write \(g=F',\ Q=\sum a_j g(a_j)\). Since \(g(y)/y^2\) increases, \(Q=\sum_j a_j^3[g(a_j)/a_j^2]\le x^{1/3}g(x^{1/3})\le .725g(.725)<.086\), so \(a=h-Q>0\).

The normalized Hessian block expansion of G139 with the present g gives nonnegative distinct triples. In the block indexed by the singleton i, take \(t=a_i,\ v_j=\nabla_i A_{jj},\ w=\nabla_i s,\ D_j=v_j-a_jw,\ \sum a_jD_j=0\). The block divided by \(\nu\) is
\[
 a\big[\sum D_j^2+2\sum_{j\ne i}v_j^2\big]
 +\sum g'(a_j)D_j^2+2\sum_{j\ne i} B(t,a_j)v_j^2+\rho w\sum g(a_j)D_j ,
\]
where \(B(t,y)=(g(t)-g(y))/(t-y)\) with diagonal continuation, \(\rho=s\nu'/\nu\in[0,1]\). In particular \(B(t,y)\ge\max(g(t)/t,g(y)/y)\) by monotonicity of \(g(t)/t\), with the zero convention. The case \(w=0\) is immediate, so normalize to \(w=1\).

For \(t\le r\) first keep the basic Codazzi lower bound \(2(1-t^2)a/(1+2t^2)>a\) from the first bracket. For every active \(y=a_j>r\) the remaining price obeys
\[
 g'(y)D_j^2+2B(t,y)v_j^2+\rho g(y)D_j
 \ \ge\ -\frac{g(y)^2}{2 g'(y)}
       + \frac{2 y}{2y-r}\, y g(y)\ \ge\ y g(y).
\]
Indeed spend half the derivative on the cross term and minimize
\(\tfrac12g'(y)D_j^2+2(g(y)/y)(y+D_j)^2\). The negative price relative to \(yg(y)\) is \((y-r)/(8y)\le .045\). This proves at least \(a+Q=h\).

Now let \(t>r\). Set \(P=1-t^2,\ V=D_i\), and use a sharper upper bound on \(Q_{\rm other}=\sum_{j\ne i}a_jg(a_j)\). Since
\[
 u=.90-.52t,\quad u^3+t^3\ge .38,\qquad
 Q_{\rm other}\le u g(u)\le.022
\]
by monotonicity of \(g(y)/y^2\), take \(\tilde a=h-tg(t)-u g(u)>0\) as a lower bound on a. Both numerical inequalities follow on \([.47,.725]\) by expansion (the degree-three Bernstein minimum of the first difference is \(>.0049\); the last bound uses \(u\le.6556\)). The cross terms at \(j\ne i\) cost at most
\(\sum_{j\ne i}g(a_j)^2/(4g'(a_j))\le .023 Q_{\rm other}<.0006\) by completing their individual derivative squares. The i cross term is retained with its sign.

Cauchy gives \(\sum D_j^2\ge V^2/P\) and \(\sum_{j\ne i}v_j^2\ge (P-tV)^2/P\). Hence the block is at least
\[
 \frac{D V^2+2B_0(P-tV)^2}P+\rho g(t)V-.0006,\qquad
 D=\tilde a+P g'(t),\quad B_0=\tilde a+g(t)/t .
\]
Dropping its linear term \(\rho g(t)V\) cannot raise the minimum over V, as \(0\le \rho g(t)\le t B_0\). The resulting lower bound is \(2D B_0 P/(D+2t^2 B_0)-.0006\).

For a short arithmetic check \(\tilde a\) has degree-five Bernstein minimum \(>.054\) on the whole interval. For
\[
 2D (tB_0)P-(tD+2t^2(tB_0))(.88h+.0006)
\]
use ordinary degree-13 Bernstein coefficients on intervals cut by \(.47,.54,.60,.725\). Their respective lower bounds for \(h=.14,.265\) are
\[
 (.000120,.00028,.00303),\qquad (.00105,.000208,.000607).
\]
Expand at \(t=l+(r'-l)v\) on each interval \([l,r']\), replacing \(v^i\) at index j by \(\binom ji/\binom{13}i\). This proves (141.1).

For (141.2), only active y occur and \(y>.47>x\). With \(z=x^{1/3}\) monotonicity gives
\[
 \sum a_i(a_i-x)g(a_i)\le z(z-x)g(z)\le .30(x-.066)^2 .
\]
Indeed for \(z\in[.47,.725]\) the difference has Bernstein minimum \(>.00026\) in degree eight. Multiply by \(b s^3\nu\). The last bound is immediate up to \(s=1\); above 1 check
\[
 (.056-.0195s^3)(.314)^2+.02(s-1)^4\ge0.
\]
The degree-four Bernstein minima on \([1,1.4],[1.4,1.6]\) exceed .00075 and .00011, and the ordinary coefficients about 1.6 exceed .00023. This proves the claim.