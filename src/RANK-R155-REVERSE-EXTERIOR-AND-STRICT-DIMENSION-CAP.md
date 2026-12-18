# R155. A reverse exterior estimate removes the top 7.5% of the ordinary dimension cap

**Statement.** At any positive maximizing T133 paired-hazard contact with \(.10\le b\le.15\), the actual essential rank \(n=d+1\) satisfies
\[
                         b^2(d+2)<3.70 .                            \tag{155.1}
\]
In particular \(b^2(n+1)<3.70\), improving the R27 constant 4 on this pressure range. No pointwise eigenvalue assumption, additional numerical optimization or ambient-dimension enumeration is used. This result does not remove all the contacts in the stated range.

Use T133, T134, S98s §1, V117 and V119. In particular \(K\) denotes the **integer knot rank** with reference mass \(\tau_{K,K+1}\), \(b_{K+1}<b<b_K\), and the exterior comparison radius \(1/x\) lies strictly between \(R_K(\tau)\) and \(R_{K+1}(\tau)\). Let \(H=\operatorname{tr}A=u-b,\ u=x_{\rm pos}\cdot\nu,\ U=Eu,\ a=1/U,\ y=a/b\in[.5,1],\ s=|A|,\ q=s^2,\ m=Es\), where E is normalized Gaussian surface measure. Let \(\kappa_i\ge0\) be the tangent curvatures and write
\[
 \Lambda=1-Eq-ab=b^2L,\quad
 h=b^{-2}E(s-1)^2(s+1),\qquad
 \mathcal Z=\sum_i\kappa_i(\kappa_i-a)^2,\quad T=E\mathcal Z/b.
\]
Here h is a norm moment, not exterior hazard. Lower-case k denotes the Kato quantity \(b^{-2}E(|\nabla A|^2-|\nabla s|^2)\), not the knot rank.

## 1. Supposing the ordinary cap is nearly attained

Suppose \(b^2(d+2)\ge3.70\). By the R27/S80 trace \((2+ab+\Lambda)U\ge b(d+3)\),
\[
                 y\le(2+b^2 L)/3.70,\qquad da^2\le2y ,
\]
the latter using \(L\le1.091T<.451\le 2y\). By V117 (117.3), its §3 improved j bound, and V119,
\[
 0\le k\le T<.413,\quad L\le 1.091T,\quad h<.600,\quad m>.978,
\]
\[
 T\le\sqrt{.62(2y-1)k}+b\sqrt{Lj}+b^2 yL,\qquad
 j\le1.29k+.175h+.130 .
\]
Also \(h\le L+y(1-m)+\sqrt{L(T-k)/.9775}\) by V119 §1. If \(T>0\), put \(r=\sqrt{1-k/T}\in[0,1]\); otherwise set \(r=0\). Then
\[
 \boxed{\ y<.5413,\quad h\le (1.091+1.057r)T+.008,\qquad
                    T\le .101-.072r^2 .\ }                            \tag{155.2}
\]
Indeed initially \(y<.544,\ y(1-m)<.012\). Given \(y\le Y,\ y(1-m)\le p\), division by T gives, if \(T>0\),
\[
 1\le\sqrt{.62(2Y-1)/T}
    +.15\sqrt{1.091(1.29+.175\cdot2.148+(.130+.175p)/T)}
    +.0225 Y\cdot1.091 .
\]
At \(T=.11,\ Y=.544,\ p=.012\) the RHS is \(<.983\), so \(T<.11\). Thus \(y<.5413,\ h<.249\) and \(1-m\le b^2(y+L+h)/2<.011\), allowing \(p=.008\). At \(T=.101,\ Y=.5413,\ p=.008\) the RHS is \(<.996\). This proves \(T<.101,\ j<.300\). Return to the original bound to obtain
\[
 (1-.0225\cdot.5413\cdot1.091)\sqrt T
 \le\sqrt{.62\cdot.0826}\sqrt{1-r^2}+.15\sqrt{1.091\cdot.300}.
\]
Squaring and using \(\sqrt{1-r^2}\le1-r^2/2\) in the cross term gives (155.2) (constant \(<.10006\), negative coefficient magnitude \(>.07254\)).

## 2. The reference radius requires a large gain

Recall the exterior integral
\[
 D(z)=D(z,b)=\int_0^\infty e^{-bt-t^2/2+Y_z(t)}\,dt,\quad
 Y_z(t)=-(1-bz)\int_0^t\frac{r}{1+zr}\,dr .
\]
By S98s §1, \(K\ge45,\ b\sqrt K\le1+.413/K\) (the \(K=8\) bracket lies above our pressure interval). Hence
\[
 \frac xb>\frac1{bR_{K+1}(\tau)}
 \ge\frac1{(1+.413/45)[\sqrt{1+.15^2/180}+.15/(2\sqrt{45})]}>.979 .
\]
In particular
\[
                     [D(x)-D(a)]/b>.0575 .                          \tag{155.3}
\]
To see this, differentiate D under the integral and average over \(z\in[a,x]\). Since \(Y_z\ge-t^2/2\),
\[
 D'(z)\ge\int_0^\infty e^{-bt-t^2}\int_0^t
                       r(b+r)(1+zr)^{-2}\,dr\,dt .
\]
Normalize the density \(e^{-t^2}r(b+r)\) on \(0<r<t\); its total is \(1/6+b\sqrt\pi/8\), its mean t is at most \(3\sqrt\pi/4<1.33\), and the conditional mean r is at most \(3t/4\). With independent uniform z, apply Jensen to the jointly log-convex \(e^{-bt}(1+w)^{-2}\) at \(w=zr\). As \(x<b\), the mean w is at most \(.15(1+.5413)\cdot.375\cdot1.33\). The factor \((1/6+b\sqrt\pi/8)e^{-1.33b}\) decreases in b, so the lower bound in (155.3) follows from
\[
 (.979-.5413)\frac{(1/6+.15\sqrt\pi/8)e^{-.15\cdot1.33}}
 {[1+.15(1+.5413)\cdot.375\cdot1.33]^2}>.0575 .
\]

## 3. Reverse comparison with damping

The outward rays of the smooth convex chamber give exactly
\[
 D(x)=\int_0^\infty e^{-bt-t^2/2}E e^Y\,dt,\qquad
 Y=Y(t)=\sum_i[\log(1+t\kappa_i)-t\kappa_i].
\]
For the following pointwise comparison fix t and put
\[
 A_t=\int_0^t\frac{r}{(1+ar)^2}\,dr,\quad
 B_t=\int_0^t\frac{r^2}{(1+ar)^2}\,dr,\qquad
 s_*=\sqrt{1-ba},\qquad \bar Y=Y_a+A_t(s_*^2-s^2).
\]
The elementary resolvent decomposition
\[
 (1+ar)^2\sum_i\frac{\kappa_i^2}{1+r\kappa_i}
 =q+a^2 r H-r\sum_i\frac{\kappa_i(\kappa_i-a)^2}{1+r\kappa_i}
\]
yields the **exact** formula
\[
 Y-\bar Y=\int_0^t\frac{r^2}{(1+ar)^2}
    \left[\sum_i\frac{\kappa_i(\kappa_i-a)^2}{1+r\kappa_i}
                         -a^2(u-U)\right]\,dr .
\]
Also \(e^Y\le\psi(st)\), \(\psi(v)=(1+v)e^{-v}\), since \(\kappa_i\le s\) in the integral of \(-Y'\). Hence
\[
 e^Y-e^{\bar Y}\le B_t\psi(st)[\mathcal Z+a^2(U-u)_+] .
\]
This follows from the tangent at Y, not a Taylor expansion through an uncontrolled curvature tail.

For the spread in s use \(\bar Y=Y_a+A_t s_*^2-A_t s^2\), with \(Y_a+A_t s_*^2\le0\). The second derivative of \(e^{-A_t s^2}\) is bounded above by \(4e^{-3/2} A_t<.894 A_t\). Expanding at \(s_*\), using \(2s_*(s_*-m)=\Lambda+E(s-s_*)^2\) and \(m\le s_*\le1\), gives
\[
 E e^{\bar Y}-e^{Y_a}
 \le A_t e^{Y_a}\Lambda+A_t(e^{Y_a}+.447)b^2h.
\]
For the cubic, \(a^2 H\le a\sqrt{da^2}\,s\le .085s\), so \(\mathcal Z\le s^3+.085s\). On \(0\le s\le.8\),
\[
 (.8-s)(s^3+.085s)\le .27(1-s)^2(1+s).
\]
Indeed the difference is decreasing up to .6 (the quadratic second derivative has a single positive zero below .6, and the first derivative is negative at 0 and .6), then convex with tangent \(.00106-.0041(s-.7)\) at .7. Since \(|\psi'|\le1/\mathrm e\),
\[
 E[\psi(st)\mathcal Z]\le \psi(.8t)bT+.27(t/\mathrm e)b^2 h .
\]
Finally \(E(U-u)_+\le\frac12\sqrt{\operatorname{Var}u}\le\sqrt{\Lambda/(8a^2)}\) by centered dilation stability.

Write \(\langle f\rangle=\int_0^\infty e^{-bt-t^2/2} f(t)\,dt\). The elementary scalar bounds needed are
\[
 \langle A_t e^{Y_a}\rangle<.235,\quad .447\langle A_t\rangle<.281,\quad
 \langle B_t\rangle<.555,\quad \langle tB_t/\mathrm e\rangle<.462,\quad
 \langle B_t\psi(.8t)\rangle<.323.
\]
For the first, on \(t\le3\), \(Y_a\le-.397t^2\) by (155.2). Integrate \(t^2(1-.1t+.005t^2)e^{-.897 t^2}/2\) on the whole positive axis; add \(.373e^{-4.5}/3\) for the tail, since \(A_t e^{Y_a}\le A_t e^{-(1-ab)A_t}<.373\). This gives \(<.2333\). For the next three, use \(A_t\le t^2/2,\ B_t\le t^3/3\), inserting \(e^{-bt}\le1-.1t+.005t^2\) for the B integral. For the last, put \(M_j=\int_0^\infty t^j e^{-t^2/2}\,dt\), \(M_0=\sqrt{\pi/2}, M_1=1,\ M_j=(j-1)M_{j-2}\). Taylor's upper bound at degree 12 gives
\[
 \langle B_t\psi(.8t)\rangle
  \le \tfrac13\sum_{i=0}^{12}\frac{(-.9)^i}{i!}(M_{i+3}+.8 M_{i+4})<.32264 .
\]
All the numeric comparisons here use only elementary powers, \(3.14159265<\pi<3.14159266\), and Taylor bounds on the exponential (e.g. on \([0,4.5]\) through order 30 with twice the next term for the error).

Together these bounds give the reverse estimate
\[
 \frac{D(x)-D(a)}b
 \le .235 b L+.641 b h+.323T+.555 y b\sqrt{L/8}.
\]
Indeed \(.235+.281+.27\cdot.462<.641\). Substitute \(L\le1.091T,\ h\le(1.091+1.057r)T+.008,\ T\le.101-.072r^2\) from (155.2), using .101 alone in the linear-in-r and square-root terms. The right side is then
\[
 \le .05317+.01027 r-.0335 r^2<.054 .
\]
This contradicts (155.3), proving (155.1). The contradiction is a geometric rank constraint at the maximizing comparison contact; no positive-contact exclusion is claimed.