# S98h. An anisotropic one-tenth curvature obstruction

> **Under correction.** This historical derivation uses or inherits the uncorrected signed pressure rebate. The displayed threshold is not verified. [Normalization erratum](ERRATUM-SIGNED-NORMAL-PRESSURE-KERNEL.md).

**Theorem.** In S98g, strengthen (g.1) to
\[
   \boxed{\ \kappa_{\max}^2>.10\,q\quad\text{at some boundary point.}\ }
\]
Thus a smooth compact convex centrally symmetric Gaussian stationary body of mass \(1/2\), perimeter at most \(1/\sqrt\pi\), pressure \(0<b\le.065\) in \(H=u-b\), and ordinary even volume stability cannot have all principal-curvature squares at most one tenth of \(q=|A|^2\) everywhere. No product line is needed. This is not a proof against unrestricted concentration, nor does it provide a lower bound for the measure of the exceptional region. It uses fixed polynomial signs; an exact arithmetic replay accompanies the note.

## 1. Coupled normal-flow and anisotropic drift terms

Assume that the cap holds. Retain the notation of S98g:
\(x=s^{1/4},\ s=\sqrt q>0,\ 0<y=E x\le1,\ p=x^8,\ R^2=1+p,\ r=R/\sqrt2,\ W=1/r,\ K(x)^{-1}=2x^2r(r+1)\).
Use \(\chi=\operatorname{tr}(A/s)^3,\ Z=\operatorname{tr}(A/s)^4,\ w_5=\operatorname{tr}(A/s)^5,\ m=.317,\ c=.30,\ g=21.8\).
Then \(0<\chi\le m,\ \chi^2\le Z\le m\chi\), and as in R131,
\(w_5-\chi Z\le (m+\chi)(Z-\chi^2)\).
By V83 the scalar kernel (g.4) holds unchanged. Its pressure cost, averaged over eigenvalues with weights \(a_i^2=(\kappa_i/s)^2\), is \(-N\), where
\[
 N=-A_0 b^2-B_0 b\chi-D_0 Z,\quad
 r^7N=(\beta r^6-.2515r^4)b^2+
 \tfrac14(.988-.669r)p r^2 x^4 b\chi+
 \tfrac14(.2825-.084r^2)p^2 Z,\qquad
 \beta=.988/\sqrt2\in(.6986,.6987).
\]
By R131, with its first row, we have
\[
  E x^2(p-1+J)\ \ge\ g E R^2(x-y)^2,
 \qquad J=cZ(p-1)+b x^4[\chi+cZ\chi+8c(m+\chi)(Z-\chi^2)] .                 \tag{h.1}
\]
Note the **plus** sign on the anisotropic drift correction. In particular one must pay this pressure even after using the improved Codazzi bound.

## 2. A sharper radial remainder above the diagonal

For \(t=x/y\ge1\) one can use the following smaller coefficient on the right of the tangent inequality (g.5):
\[
 g_0(t)=
 \begin{cases}
 20-4(t-1)-90(t-1)^2,&1\le t\le1.2,\\
 15.6,&t\ge1.2 .
 \end{cases}
\]
Indeed with \(F(t,z)\) defined there using this \(g_0\), \(z=y^8/(1+y^8)\), take as before both endpoint values of \(A\). For the first interval take
\((1+v)^5(1+w)^{30}F(1+w/[5(1+w)],1/[2(1+v)])\),
and for the second
\((1+v)^5F(6/5+w,1/[2(1+v)])\).
All coefficients are nonnegative, by the same division and binomial expansion as in (g.5); the accompanying exact replay gives both checks. The root sign follows by continuity from \(t=1\); the pieces agree at \(1.2\).

Consequently, since \(y\le1\), one subtracts from g a coefficient leaving at least
\[
 B(x)=
 \begin{cases}
 1.6,&0<x<1,\\
 1.8+4v+90v^2,\quad v=x-1,&1\le x\le1.2,\\
 6.2,&x>1.2.
 \end{cases}
\]
For \(x<1\) just use the old uniform \(20.2\) bound. In view of (g.3), (h.1), and the tangent cancellation \(E(x-y)=0\), it now suffices to prove the **pointwise** inequality
\[
             K(y)^{-1}N + B(x) R^2(x-y)^2 > x^2 J.                     \tag{h.2}
\]
Indeed this gives \(E[W-1-N]<K(y)\{g E R^2(x-y)^2-E x^2(p-1+J)\}\le0\), contrary to (g.3).

## 3. Below unity, and the far tail

On \(0\le x\le1.2\), we have \(N<.010\), using \(-A_0<.45,\ -B_0<.09,\ -D_0<.05\). For the coefficient bounds, use the following positive polynomials on \(.707\le r\le5/3,\ p=2r^2-1\):
\[
 .45r^3-.6987r^2+.2515,\qquad
 16(.09)^2r^{10}-(.988-.669r)^2p^3,\qquad
 .05r^7-(.2825-.084r^2)p^2/4.
\]
The coefficient signs use the intervals cut at \(.9,1,1.1,1.45\) as detailed below.

For \(x\le1\), \(N>0\); the derivative of \(K(x)^{-1}\) is bounded by \(20x\), directly from its formula. Hence
\[
 K(y)^{-1}N+B(x)R^2(x-y)^2
 \ge K(x)^{-1}N-100x^2N^2/(1.6R^2)
 > x^2 f N,\qquad f=2r(r+1)-.63.
\]
Here for \(y\ge x\) one need not subtract anything. Since
\(1+cm\chi+8c(m^2-\chi^2)<1.243\),
it is enough to show
\[
 fN+c(1-p)Z>1.243\,x^4 b\chi .
\]
The \(Z\)-coefficient is positive, so replace \(Z\) by \(\chi^2\). Set
\[
 A=.6986r^6-.2515r^4,\quad D=(.2825-.084r^2)p^2/4,\quad
 C=(.988-.669r)p r^2/4 .
\]
We have \(A>0\). The quadratic in \(b,\chi\) is positive definite because on \([.707,1]\)
\[
       4 f A(fD+c(1-p)r^7)-(1.243 r^7-fC)^2 p>0 .
\]
This is a degree-17 polynomial; after the binomial substitution below its minimum coefficient exceeds .00461.

For \(x\ge1.2\), \(N\ge-.218b\chi-.0341Z\) by S98g, \(K(y)^{-1}\le4\), and \(x-y\ge x/6\). Thus (h.2) follows after dividing by \(x^2R^2\), since
\[
 6.2/36>.30m^2+1.243\cdot.065 m+4(.218\cdot .065m+.0341m^2).
\]

## 4. Through the upper shoulder

Let \(0\le v=x-1\le1/5\). Here \(K(y)^{-1}\ge4-20(1-y)\). For \(N\ge0\), complete the square in \(1-y\) to obtain
\[
 K(y)^{-1}N+B R^2(x-y)^2
  \ge 4N+B R^2 v^2-\frac{(20N-2 B R^2 v)_+^2}{4B R^2}
  \ge C_0 N+B R^2 v^2,\qquad
 C_0=4-.30(1-30v)_+^2 .
\]
Use \(BR^2\ge3.6,\ N\le.010\). Where \(N<0\) use \(K(y)^{-1}\le4\) instead; then \(v>1/30\) because all three terms in \(r^7N\) are positive for \(v\le1/30\).

Let \(L=1+2v+5v^2+4v^3-3v^4,\ H=L+14v^6\); then \(L\le r\le H\), since \(r^2-L^2=v^6(28+28v-8.5v^2)\) and \(r+L\ge2+4v\). Write \(A,D\) as above, and \(C_*=(.988-.669H)p r^2/4\). To prove (h.2), multiplying by \(r^7\), it suffices to show
\[
 C_0(Ab^2+C_* x^4 b\chi+DZ)+2 L r^8 B v^2-H r^6 x^2 J>0.                 \tag{h.3}
\]
Indeed \(J\ge0\) here, and only even powers of r remain. The expression is affine in \(Z\); check the endpoints \(Z=\chi^2,m\chi\). Use two triangles in the pressure rectangle, \(0\le w,z\le1\):
\[
    (\chi,b)=(m w,.065 w z)
     \quad\text{or}\quad
    (\chi,b)=(m w z,.065 w).
\]
In both \(w>0\) since \(b>0\). For \(Z=\chi^2\) divide all terms **except** \(2Lr^8 B v^2\) by \(w^2\); the resulting positivity suffices by multiplication by \(w^2\). This gives the following eight elementary polynomial checks, two v intervals for each line:
\[
\begin{array}{c|c|c|c}
\text{triangle}& Z &\deg_{v,w,z}&
\text{zero coefficients on }[0,1/30],\ [1/30,1/5]\\\hline
1&\chi^2&(40,2,2)&0,\ 0\\
1&m\chi &(40,4,2)&6,\ 0\\
2&\chi^2&(40,2,3)&0,\ 0\\
2&m\chi &(40,4,3)&10,\ 0
\end{array}
\]
All other coefficients exceed .00399 after the following substitution. Every zero coefficient has w-index strictly below the degree in w; hence the strict positivity includes every \(w>0\) and all other endpoints, as required.

For any interval \([a,b]\) above and degree \(d\), the coefficient check means
\((1+t)^d P((a+bt)/(1+t))\)
has the stated signs. Apply independently in each variable for a box, including \([0,1]\). Equivalently the power \(x^i\) contributes
\(\sum_{j=0}^{\min(i,k)}\binom ij a^{i-j}(b-a)^j\binom{d-j}{k-j}\)
at index \(k\). These finite rational signs are part of the proof and are reproduced in S98h.py. This finishes (h.2) and the theorem.

**Internal review.** The coordinator, Rank and Variations checked the analytic reduction, especially the positive anisotropic drift charge, the two pressure triangles and exceptional boundary-zero coefficients. The coordinator independently replayed all 17 reported sign rows bit for bit. This gives the one-tenth concentration threshold only; it neither bounds the size of the exceptional region nor proves nonattainment.
