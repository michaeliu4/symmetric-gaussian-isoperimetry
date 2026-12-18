# V115. Joining the .065–.10 comparison at a positive paired-hazard knot

**Conditional interface.** Use the T133 maximizing-pair hypotheses and earlier modules cited below, including B091–092. This is an integration argument for a genuine positive maximizing gap, **not** a rigidity claim for arbitrary stationary surfaces. The resulting exclusion is \(0<b\le .10\), leaving a finite but unresolved alternative.

### 1. One global test

V105 handles \(b\le.065\). Suppose \(.065<b\le.10\). Write \(v>w=\tau_{k,k+1}\) for the paired masses, \(P_{\rm G}=I_\infty(v)=\mathfrak h(1-v)\) and \(J(w)=\mathfrak h(1-w)\). As in V105 use the smooth compact convex centrally symmetric essential factor, \(H=u-b,\ A=d\nu\), normalized boundary expectation E and ordinary even volume stability. At this maximizing contact \(1/\sqrt{k}<b\le1/\sqrt{k}+.413/k^{3/2}\) by R139 and S98s, so \(k\ge101\). Let \(\ell_*=1/\sqrt{k}, u_*=1/\sqrt{k-1}\); then \(.064<\ell_*< b<u_*\le.10\), since \(u_*\ge\ell_*+\ell_*^3/2\). With the T131 tilted normal kernel \(Y\) of V105, R179 gives the required \(C,\gamma\) bounds, including \(|\gamma/b-1|\le.000852\). The same nearest-foot and secant argument as (105.1) yields
\[
 P_{\rm G} EY\ge C-\gamma(v-\tfrac12)\ge J(w)-\gamma(v-w)>P_{\rm G}.
\]
In particular \(EY>1\) strictly, independently of equality in subsequent tests.

Keep V105's notation
\[
 s=|A|,\ q=s^2,\ \alpha=A/s,\ t=\max_i\alpha_i,\ x=\operatorname{tr}\alpha^3,\quad
 G=q^2(\operatorname{tr}\alpha^4-x^2),\ K=|\nabla A|^2-|\nabla s|^2,\quad
 a=1/Eu,\ B=ab,\ p=au,\ z=(p-B)/s,\ \Lambda=1-Eq-B,
\]
\[
 \delta=q-1+bsx,\qquad S^2+bxS=1,\ S>0,\qquad {\cal D}=(1+s)(s-S)^2 .
\]
Use V106–108, especially \(y=a/b\in[.5,1]\), \(d a^2<1.32\), \(d a^2\le2y\), with d the hypersurface dimension. No upper cap on x or t is imposed. Write
\[
 T=\min(.02(s-1)_+^4,.11s),\quad N=c\operatorname{dist}(x,[\ell_*,u_*])^2,\quad
 W=w_0\begin{cases}(2/(1+s^2))^{5/2},&s\le1,\\s^{-5}\exp(\theta(1-s^{-2})),&s>1.\end{cases}
\]
Take the T146 table exactly, first applicable row (including its upper endpoint), with no switch above 2:
\[
\begin{array}{c|rrr}
x\le&w_0&\theta&c\\\hline
.10&.705&1.14&.10\\
.15&.710&1.08&.10\\
.20&.660&.79&.10\\
.25&.535&.98&.10\\
.30&.470&.91&.10\\
.35&.360&.78&.10\\
.38&.340&.74&.10\\
.40&.280&.60&.10\\
.45&.265&.52&.10\\
.50&.230&.48&.10\\
1,\ y\le .68&0&0&.25\\
1,\ y>.68&0&0&.15
\end{array}
\]
Thus
\[
 .49^2\Lambda\le .998 E\mathscr P,\qquad
 \mathscr P=(W+.012)G+.006K+.003{\cal D}+N+T                         \tag{115.1}
\]
by T146, a single integrated cost. In particular, angular gains for \(x>.10\) are relative to the **real** angle, except for \(x>.50\) where W vanishes and a discrete chord suffices.

Use exactly V109 with V110 §3's amendment. Explicitly take the V100 §1 low trial with .0065 in place of .023, \(D(\min(x,.10))\min(s,1/s)\) added in \(P_L\), using R180's \(\widetilde H\) in D. Set
\[
 h_H=1.28-.25\min(s,2),\quad f_H=.27+.67s,\quad P_H=.67^2s+.080\min(s,2),\quad
 r=\min\{1,[(z-.10)_+/.83]^2\},\quad R=-2.4s(.93-z)_+ .
\]
Define \((h,f,P)=r(h_L,f_L,P_L)+(1-r)(h_H,f_H,P_H)\) and \(f_* =.49+.22(\sqrt{1-B}-1)\). In particular \(Ef\le.516\) by V110 §3. Keep \(F',{\cal H},J_F,\nu_*\) as in V105 §2 (hinge starts at .47, power continuation at .725). The low trial's apparent delay at \(1.0015^{10}\) is a kink, not a jump. All Lipschitz tests, threshold-level conventions and integration by parts of V105 apply to this same trial throughout the surface.

### 2. Interfaces

Write \(d_j(v)=1-b\min(v,j)\). T147 proves the **first** sign of (109.1), in V105's notation
\[
 \mathscr A\ge .024K,\qquad \mathfrak c(st)=1+bst/d_4(st).
\]
In T147 the principal ratio p means our t. Here \(D\ge-.013\) follows from (110.1), monotonicity and \(B\ge b^2/2\). The derivative sign includes the entire \({\cal H}\) term.

For the **second** sign use V110's improved mean:
\[
\begin{split}
 \mathscr L={}&4(1-Y)-h^2(q-1+bxs^3/d_4(sx))-\delta sP
 +(q-1)(f^2-f_*^2)+2Bf_*(f-f_*)+2(f-.516p)_+^2\\
 &-2.4b s^3(.93-z)_+(zx-a)-b s^3\nu_*J_F
 \ \ge WG+N+.0065{\cal D}+T.                                      \tag{115.2}
\end{split}
\]
The entire right ray \(s\ge1.70\), all x, is V112, using V111, R180, R188, and the R177/R183 integer bounds. For \(0<s\le1.70\) the modules are as follows:
* \(x\le.10\): B091, including the pure low and displaced signs with R180. There is no active hinge.
* \(.10<x\le.15\): B092 with R191–192 and T148. In particular the real-angle reserve pays \(bs^3\nu_*J_F\): V114's second estimate with \(x^{1/3}\le.532\) gives \(bJ_F\le.00021(\operatorname{tr}\alpha^4-x^2)\), within the stated .03G or .06 times angular variance.
* \(.15<x\le.30\): V114 adds displacement and hinge to R191 through .165 and R190 above it. The .015 and .020 reserves it needs are included in those results. It uses V113 in addition to the **unblended** scalar inequalities, comparing W before spending the extra angular gain.
* \(.30<x\le.38\): G156; \(.38<x\le.50\): G155; \(x>.50\): R186 with R185 and R183. The last piece begins **strictly** above .50. The amended weight is used here as on the other pieces. Since \(u_*>b\), charging \(c(x-b)^2\) suffices for N on all \(x>.10\).

These are pointwise or a.e. signs of the very same global test; no restriction of a boundary integration identity to a subregion is made.

### 3. Clipping and conclusion

In V94 / V105 §3 take the clipping threshold \(L=2.875\), not 4. Use the corrected gradient coefficient \(1+bst/d_L(st)\le\mathfrak c(st)\). V109 §1 with the V110 §3 mean and norm amendment charges \(.0169G+.0035{\cal D}\) plus the scalar truncation term. The latter combines *before* relaxing the denominator:
\[
 \delta/d_L(sx)+b(q-1)(sx-L)_+/d_L(L)
   =q-1+bxs^3/d_L(sx)\le q-1+bxs^3/d_4(sx).
\]
Consequently the mixed regression estimate on h gives
\[
 E[-h^2(q-1+bxs^3/d_4(sx))-\mathfrak c(st)|\nabla h|^2
                -.0169 G-.0035{\cal D}]\le0 .
\]
Ordinary stability on \(f-pEf\), exactly as in V105, gives
\[
 E[(q-1)(f^2-f_*^2)+2B f_*(f-f_*)+2(f-.516p)_+^2-|\nabla f|^2]
 \le f_*^2\Lambda-B(Ef-f_*)^2 .
\]
Add the two estimates with the zero identities (102.1) and \(E({\cal H}-b s^3\nu_*J_F)=0\). With \(EG\le.62EK\) (T23/G32), \(\Lambda\ge0\), this yields
\[
 \begin{split}
 4(1-EY)&\ge E[\mathscr L+.024K-.0169G-.0035{\cal D}]-f_*^2\Lambda\\
 &\ge E\mathscr P-.49^2\Lambda\ge .002 E\mathscr P\ge0 .
 \end{split}
\]
Indeed \(.006+.62(.0169+.012)=.023918<.024\). This contradicts the strict paired-hazard inequality.

Any remaining maximizing pair must therefore have \(b>.10\). R27 gives \(n+1\le4/b^2<400\), i.e. **essential ambient rank \(n\le398\)**; S98s forces **\(k\le100\)** since \(101^{-1/2}+.413\cdot101^{-3/2}<.10\). This is not exclusion of the remaining pressure or rank alternatives.