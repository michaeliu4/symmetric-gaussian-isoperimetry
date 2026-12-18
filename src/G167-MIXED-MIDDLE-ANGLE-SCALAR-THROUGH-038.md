# G167. Medium angle at the .15 pressure target

Use T133, V120, V123, T150, G166 and R201b. This proves the scalar inequality in this setup for
\[
   .24<x\le.38,\qquad 0<s\le1.70,\qquad .10\le b\le.15 .
\]
The argument is pointwise; it requires no global cutoff on x. It does not prove the accompanying gradient inequality or any full profile claim.

Put \(a=b y\), \(1/2\le y\le1\), \(B=ab\), \(z=a\sum\alpha_i\), \(q=s^2\), \(v=bx\), \(\delta=q-1+vs\), \(S^2+vS=1\). Let \(u=1/\sqrt{k-1}\) be the **upper** active endpoint, not the geometric support. The low triple \(h_L,f_L,P_L\) is V120; on this radial range use
\[
 h_H=1.28-.335(s-.075s^2),\quad f_H=.32+.67s,\quad
 P_H=.67^2 s+.335^2(s-.075s^2).
\]
Use \(\beta=\operatorname{clip}((z-.15)/.78,[0,1])\), \(r=\beta^2(1+.18(1-\beta))\), \(h=rh_L+(1-r)h_H\), similarly for f,P. With \(f_*=.49+.22(\sqrt{1-B}-1)\), \(m=.51758\) (V123), J and \(\nu\) as in G166, we claim
\[
\begin{split}
 4(1-Y_\alpha)-h^2\delta/(1-vs)-\delta sP
 &+(q-1)(f^2-f_*^2)+2B f_*(f-f_*)+2(f-m(sz+B))_+^2\\
 &-2.4bs^3(.93-z)_+(zx-a)-bs^3\nu J\\
 &> WG+.135(x-u)^2+.003(1+s)(s-S)^2+.02(s-1)_+^4 .
\end{split}                                                    \tag{167.1}
\]
This is the unclipped scalar formula, since \(sx<.65\) and \(s<2.875\).

## 1. A tighter hinge offset

The V120 correction D on this interval is constant in x. We use
\[
  -.035\le D\le D_+:=-.0192+.08b-(1.148+1.97b^2)b^2+.223B.
\tag{167.2}
\]
The lower bound is V120. Put \(\sigma=S(bu),\ w=1/\sigma,\ t=bu\). Its upper slope \(d_u\le1+.128u^2\): in V120's order-five formula use \(w\le1+.504u^2\) and \(b\le u\). The term A is at most \(1+.125u^2-.029u^4\) since \(T_2\le.016\), the \(u^6,u^8\) pair is nonpositive, and \(.504/8-5/32+4(.016)<-.029\). The \(D_1\) term costs at most \(.0852(1.06)u^4\) by R179. The explicit \(T_3,T_4\) costs are at most \(.167u^6\) and the last terms cost \(24u^{10}\), proving the bound. At the endpoint there is **no interpolation loss**.
From V120, \(\epsilon_F\le.217B-.104t\), \(\Delta(\sigma)\le-.762(t/2-t^2/8)\), and \(h_L(\sigma)^2/\sigma\ge .7921+.92t\) using \(-h'_L\ge.619,\ 1-\sigma\ge.497t,\ w\ge1+t/2\). Consequently
\[
 \sigma^2 D_*(u)\le .128u^2-1.2771t-.824t^2+.217B<0 .
\]
Multiply by \(1+t\le1/\sigma^2\), add \(.08(u-.24)\), then decrease u to b. This is an upper bound since the derivative of the resulting expression is at most
\(.08+(.256\cdot1.012-1.2771)b<0\). Expansion at \(u=b\) gives (167.2).

## 2. Comparison in the support variable

Set \(Z=\max(.15,\min(z,.93))\). For \(z\ge.93\) take Z=.93 and drop the positive square. For \(z\le.15\) take Z=.15; this decreases the positive part and increases the subtracted displacement, and r is unchanged. In the latter case \(xZ<a\), so the variance lower bound below remains true. For \(z\le.93\) use
\[
  2(f-m(sz+B))_+^2 \ \ge\ 2(f-m(sZ+B))^2-.00019 .
\]
Indeed \(f\ge f_L\) and \(f_L-.51758(.93s+.0225)\) is minimized at 1.025, with value above \(-.00953\).

Use \(F_{201}\) for the R201b polynomial lower bound of \(4(1-Y_x)\). On \(s\ge.88\), by (166.1) replace \(4(1-Y_\alpha)-bs^3\nu J-WG\) by
\[
    F_{201}+\frac{c}{10^4 s}V_0,\qquad
 V_0=\frac{(xZ-a)^2}{1.38-Z^2}.
\]
Here \(V\ge V_0\) by weighted Cauchy under \(\alpha_i^2\) against \(a/\alpha_i\), V118 and the clipping just described. When (166.2) is available, use **instead** \(F_{201}+\min(c' V_0,d')/(10^4s)\), i.e. prove each of the two comparisons. For \(s\le.88\), use R193–197's **real** angular price WG directly and take
\(F_{201}-bs^4P(P-x_{\rm lo})g(P)\), where P is now the row's upper angular bound in G166. Indeed \(J\le x(P-x)g(P)/P^2\) since \(g(t)/t^2\) increases through P, and \(x\le P^3\).

In the low term only, replace \(D\delta\min(q,1)\) by its majorant
\[
 \begin{cases}
 q[-.035(q-1)+D_+vs]& (s\le1),\\
 D_+\delta &(s\ge1).
 \end{cases}
\]
Replace the total f terms preceding the square by
\[
  (q-1)(f^2-.49^2)
  +B[e(q-1)+.98(f-.49)]-.000056 ,
  \quad e=.109\ (s\le1),\quad .1078\ (s\ge1).
\]
Indeed \((.49^2-f_*^2)/B=.0484+.1188/(1+\sqrt{1-B})\in[.1078,.109]\), while the remaining correction \(2B(.49-f_*)(.49+f_*-f)\) is above \(-.000056\) by \(f\le1.459,\ f_*\ge.4875\). Finally \((x-u)^2\le(x-b)^2\) and
\((s-S)^2\le(s-1+v/2)^2+(1-s)_+v^2/4\), by \(1-v/2\le S\le1-v/2+v^2/8\).

## 3. Short polynomial signs

Use four branches ending at \(.7,1,1.025,1.70\), always respecting the G166 cuts. On the left let \(t=s,n=t,d=1\); on the right \(t=(s-1)/(s+1),n=1+t,d=1-t\). On the right use the following polynomial majorants before clearing. For \(s^\lambda\), set
\[
 A_\lambda(t)=\sum_{i=0}^{12}a_it^i,\quad
 a_0=1,\ a_1=2\lambda,\quad (i+1)a_{i+1}=2\lambda a_i+(i-1)a_{i-1}.
\]
This is the Taylor recurrence by differentiation. In \(h_L\) replace \(s^{-.75}\) by \(A_{-.75}+3t^{13}\). In \(p_0\), replace \(s^{.155}\) by \(A_{.155}+3t^{13}\) and \(s^{-1.5}\) by \(A_{-1.5}-81t^{13}\). This follows by comparison with exponents 1 and 2 giving \(2,4i\) as absolute coefficient bounds for i positive, with \(t\le7/27\). First simplify the delay term on its two branches: before the switch use \(s^2-s^{.155}\); after use \(1.025^{1.845}>1.04661157\) (compare 200th powers). The collected coefficient of \(s^{.155}\) is positive on both branches.

Take the difference left minus right in (167.1) after these replacements. Multiply by \(nd^5(d-vn)\), also by \(1.38-Z^2\) when using \(cV_0\) or \(c' V_0\), and cancel n below .7. Use ordinary tensor Bernstein coefficients with no degree elevation required: for sums with the extra angular term, take in each variable the larger separate degree of the two summands. The intervals in x are the last six G166 rows, in t the images of the cuts above, in b and y their full intervals and in Z the successive halvings of \([.15,.93]\) (stop as soon as all coefficients are positive; at most six halvings); also separately the clipped upper value Z=.93 with the positive square omitted. For clarity, the transform in a variable of degree n on \([l,u]\) sends its j-th monomial to the coefficients of \((l+uX)^j(1+X)^{n-j}\) divided by the corresponding binomials.

The minima on each of the four branches, rounded down, are:
~~~
     X        [0,.7]     [.7,1]     [1,1.025]   [1.025,1.70]
    .270      .00828     .000364    .000411     .0000518
    .300      .01019     .000409    .000781     .000153
    .325      .01143     .001779    .000567     .000193
    .350      .01086     .000436    .001631     .000122
    .365      .01036     .002446    .003914     .0000577
    .380      .00982     .003260    .004734     .0000245
~~~
The companion rational G167-replay includes the R201b coefficients directly; it checks these elementary scalar inequalities, not a search over Gaussian sets.

**Correction to §2 (small z).** In the case \(z\le.15\) the sentence "\(xZ<a\)" is incorrect: \(xz\ge a\) by Cauchy. The comparison at \(Z=.15\) is nonetheless valid by retaining the decrease in the positive square (Variations' audit). For \(s<.88\) no \(V_0\) is used. Otherwise \(0\le xz-a\le xZ-a\le.007\). On \([z,.15]\) the derivative of \((xZ-a)^2/(1.38-Z^2)\) is between zero and .0041 by substitution, so replacing its argument in either angular lower bound costs at most \(.005(.15-z)\), including the minimum in (166.2). But \(f=.32+.67s\) here, and the magnitude of the negative derivative of the positive square is at least \(4(.508)(.88)[.32+(.67-.518\cdot.15).88-.518\cdot.0225]>1\). Thus this pays that cost. The argument applies to G168 as well (there the sector is empty). No arithmetic or interval changes.