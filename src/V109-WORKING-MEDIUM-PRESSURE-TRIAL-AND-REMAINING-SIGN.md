# V109. Medium-pressure setup, mean and derivative budget

**Scope / status.** This pins the exact setup for the medium-pressure comparisons below, not their pending scalar or derivative signs. Use V105's maximizing T133 pair with \(.065\le b\le.10\), so \(\ell_*=1/\sqrt{k}<b,\ u_*=1/\sqrt{k-1}\le .10\), and V106–108 including \(y=a/b\in[.5,1]\), \(\ell^2=d/U^2\le2y,\ \ell^2<1.32\). Use R179 on the active parameters. All other notation as in V105, e.g. \(z=aH/s,\ p=sz+B,\ B=ab\).

Retain the low trial, blending weight and support multiplier of V105, with the new R180 in the definition of \(D(\min(x,.10))\), and use the same high trial except for raising .075 to .080:
\[
 h_H=1.28-.25\min(s,2),\quad f_H=.27+.67s,\quad
 P_H=.67^2s+.080\min(s,2),\quad
 r=\min(1,[(z-.065)_+/.865]^2),\quad R=-2.4s(.93-z)_+.
\]
Thus \(h=r h_L+(1-r)h_H\), similarly for \(f,P\). Retain \(f_* =.49+.22(\sqrt{1-B}-1)\), \(F', {\cal H}, J_F,\nu_*\) exactly as V105. In particular \(J_F\le .226 x(x^{1/3}-x)<.0871x\).

## 1. Mean and clipping (proved)

**Mean.** In the V103 first majorant use \(B\le.01\) instead of \(.065^2\), increasing it by at most \(.96(.01-.065^2)\). The numerical polynomial bound for the original majorant is unchanged: on the tail \(w=p-1\le1.15s-1+.01\le1.257s-1+.065^2\) by V108. Thus
\[
 Ef\le.4936+2.35\cdot.01175+.96(.01-.065^2)<.527.
\]
Here \(H_0<.01175\) by V107. With that same V102 argument,
\(\|(1-r)s\|_2\le1.57\sqrt{1.15H_0+.0001}<.185\).

**Clipping.** Change the V94 clipping level to \(L=2.875\), using \(d_L(t)=1-b\min(t,L)\). In (94.3) the weighted fluctuation of h is bounded by
\[
 \sqrt{Eq(h-.905)^2}\le.8\sqrt{H_0/2}+.125\cdot.185 .
\]
Indeed \(s|h-.905|\le.8\sqrt{(1+s)/2}\,|s-1|+.125s(1-r)\) by the two scalar trials. For \(h_L,\ s\le1\) use \(s(.375+.235s)\le.61\sqrt{(1+s)/2}\); above 1 the polynomial
\(.64(t^4+1)(t^4-1)^2-2\cdot.905^2(t^4-t)^2\)
has nonnegative coefficients in \(t-1,\ t=s^{1/4}\). For \(h_H\) use \(.125+.25|s-1|\) on \([0,2]\), then .125. By V107 and (94.3),
\[
 b^2\|R_h\|_F^2\le\frac{.10}{.495\cdot.955^2}
 \left[.905\sqrt{.12}+\sqrt{.45}\left(.8\sqrt{.01175/2}+.125\cdot.185\right)\right]^2<.0304 .
\]
We have \(s(s-L)_+\le.112{\cal D}\): the difference
\(.112(s+1)(s-1)^2-s(s-L)\) has positive Bernstein coefficients from L to 4 and 4 to 5, and positive coefficients about 5. Also
\[
 b^2h^2/d_L(s)^3\le .0169.
\]
For \(s\le.468\) bound h by \(1.28-.14s-.235s^2\); on \([.469,2]\) use \(1.28-.25s\), extending the first alternative to \(s=.11/.235\) and the second down to this same transition. The two polynomial differences after multiplying out the denominator have Bernstein coefficients \(>.00034\) on \([0,.47],[.46,2]\) respectively. Subsequently use \(h\le.78\). As in V94 the angular Jensen error in that note's \(D_L\) is at most \(.0169G\). The term \(b^2\|R_h\|^2 s(s-L)_+\) costs less than \(.0035{\cal D}\). The exact combined scalar cost is
\[
 h^2\left[\frac{\delta}{d_L(sx)}
              +b(q-1)(sx-L)_+/d_L(L)\right]
     =h^2\left[q-1+\frac{bxs^3}{d_L(sx)}\right]
     \le h^2\left[q-1+\frac{bxs^3}{d_4(sx)}\right].
\]
The derivative coefficient in V105 can likewise use \(1+bst/d_4(st)\) as an upper bound on \(1+bst/d_L(st)\), \(t=\max\alpha_i\).

## 2. Exact targets under development

Use \(T=\min\{.02(s-1)_+^4,.11s\},\ N=c(x)\operatorname{dist}(x,[\ell_*,u_*])^2\), with \(c=.10\) on \(.10<x\le.50\), \(c=.25\) on \(x>.50,\ y\le.68\), \(c=.15\) on \(x>.50,\ y>.68\). The inner \(x\le.10\) price is per the T146 proposal. Let \(W=w{\cal B}_\theta\) with \({\cal B}_\theta\) from V105, rows by upper x endpoint as follows (T146 prototype):
\[
\begin{array}{c|rr}
x&w&\theta\\\hline
.10&.705&1.14\\
.15&.710&1.08\\
.20&.660&.79\\
.25&.535&.98\\
.30&.470&.91\\
.35&.360&.78\\
.38&.340&.74\\
.40&.280&.60\\
.45&.265&.52\\
.50&.230&.48\\
1&0&0
\end{array}
\]

Under these proposals it suffices to prove
\[
\begin{split}
 {\cal H}&+(P/s+2.4z(.93-z)_+-.024)K+P_s|\nabla s|^2+
 P_z\nabla s\cdot\nabla z+P_x\nabla s\cdot\nabla x
 +2.4{\bf1}_{z<.93}s^2|\nabla z|^2\\
 &\hspace{16mm}\ge|\nabla f|^2+\left(1+bst/d_4(st)\right)|\nabla h|^2,\\
 4(1-Y)&-h^2[q-1+bxs^3/d_4(sx)]-\delta sP
 +(q-1)(f^2-f_*^2)+2B f_*(f-f_*)+2(f-.527p)_+^2\\
 &\hspace{16mm}-2.4 b s^3(.93-z)_+(zx-a)-b s^3\nu_*J_F
 \ \ge WG+N+.0065{\cal D}+T .
\end{split}                                                     \tag{109.1}
\]
Indeed with \(EG\le.62EK\), the K price \((.012+.0169)\cdot.62+.006<.024\) suffices once the T146 integrated bound
\(.49^2\Lambda\le E[(W+.012)G+.006K+.003{\cal D}+N+T]\)
is secured. No sign on (109.1) or this last bound is asserted here.
