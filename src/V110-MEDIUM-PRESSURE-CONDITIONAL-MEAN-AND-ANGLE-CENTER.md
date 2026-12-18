# V110. A conditional-mean quadratic and the small-node center

Use V109 exactly, in particular \(.065\le b\le .10,\ a=1/U,\ B=ba,\ p=u/U,\ z=(p-B)/s\). The improved positive part in (109.1) may use **.515** instead of .527. We also bound V100's center correction D with R180 at this enlarged pressure. Neither estimate asserts the remaining signs.

## 1. A sharpened mean

Put \(w=p-1\), \(\phi=.27+.22s+.35(s-1.015)_+\), \(F=.27+.67s\). Since \(f_L\le\phi\), \(B\le.01\),
\[
 f\le F-(F-\phi)\min(1,(w+Y)_+^2/T),\qquad Y=.99-.065s,\quad T=(.865s)^2.
\]
We claim that
\[
 f\le d+jw+g w^2,\quad
 d=.4985+.262(s^2-1)+1.84(s-1)^2(s+1),\quad j=-1.60(s^2-1)-.232,\quad g=2.38 .
\]
On \(s\le4\) the two quadratics in w corresponding to the two alternatives in the minimum dominate their respective trials, since
\[
 g(d-\phi)-j^2/4>0,\qquad
 T[g(d-F)-j^2/4]+(gY^2-jY+d-F)(F-\phi)\ge0 .
\]
These are the degree-four and degree-six signs obtained by square completion. For the lower branch of \(\phi\), the Bernstein coefficients on cuts \(0,.8,.94,1,1.02\) exceed .00018 and .016, respectively (except a structural zero at 0 on the second). For the upper branch use cuts \(1.015,1.05,1.10,1.20,1.5,2,3,4\), giving lower bounds .0100 and .00192. Also \(2gY-j>0\) on this range, so the constant trial at \(w<-Y\) is covered by the boundary value there. On \(s\ge4\), \(w\le1.15s-.99\) by V108, below the quadratic vertex. Inserting this bound into \(d+jw+gw^2-F\) gives a quadratic with coefficients about 4 exceeding 3.15; the cubic coefficient cancels.

In expectation \(E w=0,\ E(q-1)w=\Lambda,\ E w^2\le\Lambda/2\). In V107 notation \(h\le\min(1.175,1.5L+.316)\) by AM–GM in §2. Hence
\[
 Ef\le .4985+b^2[1.84h-.262y-.672L] <.515 .
\]
Indeed \(y\ge.5\) and the upper bound from the two lines is maximized where \(1.5L+.316=1.175\), giving at most .51496168.

## 2. The center at and below \(x=.10\)

With the same definitions as V100 §1, replacing R166 by R180, we have for \(0<x\le.10\)
\[
 -.013\le D(x)\le.004,\quad -.136\le D'(x)\le0,\qquad
 .0001-.140 b+.210 B\le D(.10)\le .00155-.128 b+.220 B.             \tag{110.1}
\]
Derivatives at knots are understood one-sided. Write \(v=bx,\ S=\sqrt{1+v^2/4}-v/2,\ f_c=.27+.22s,\ h_L=1.28-.14s-.235s^2\) on the left, and \(p_0=s^2(.083+.043s+.054975s^2)\). In particular \(.995\le S\le1,\ .497\le -S_v\le.50\). With \(e=.49,\ c=.22\), simplification gives
\[
 \begin{split}
 S^2D(x)&=\widetilde H(S,x)-1+\Delta(S)+\epsilon_F-v h_L(S)^2/S,\\
 \Delta(s)&=1+ f_c(s)^2-e^2-h_L(s)^2-p_0(s),\\
 \epsilon_F&= e^2-f_*^2+
 \frac{2cB f_*-v[2cS f_c(S)+f_c(S)^2-f_*^2]}{\sqrt{4+v^2}}.
 \end{split}
\]
Direct bounds are
\[
 .78\le\Delta'(S)\le.82,\quad
 .214 B-.110v\le\epsilon_F\le .217 B-.106 v,\quad
 -.109\le\partial_v\epsilon_F\le-.10,\quad
 .819\le h_L(S)^2/S\le .834,\quad
 .819\le\partial_v[v h_L(S)^2/S]\le.845 .
\]
Indeed \(\Delta'\) is cubic, with Bernstein coefficients in \([.804,.810]\) over \([.995,1]\). For the middle term \(f_*, f_c(S)\in[.48889,.49]\), \(e^2-f_*^2=cB(e+f_*)/(1+\sqrt{1-B})\). The square bracket lies in \([.2128,.2168]\), its v derivative is between −.265 and 0, and the reciprocal denominator derivative has absolute value at most .00125. For the last term \(h_L(S)\le.90805\), \(-h_L'\le.61\).

At \(x=.10\), R180 gives \(\widetilde H(S,x)=d_{.10}\in[1.00030,1.00135]\) since \(Z_{.10}\ge.99913,\ d_z\ge Z_z(1+.120z^2)-.00175 b\cdot.52(z+b)\). Thus
\[
 .00030-.1354b+.214 B\le S^2 D(.10)\le .00135-.1305b+.217 B .
\]
Both bounds are negative; dividing by \(.99\le S^2\le1\) yields the endpoint claim.

On the entire interval the local nodes satisfy \(|S-S_i|\le.000026\). By R180 the interpolated value is within .000021 of the interpolated \(d_i\in[.99899,1.00135]\). Indeed for each endpoint, \(H_i(s)=d_i/g_i(s)\) has
\[
 -\partial_s\log H_i=
 \frac{k_i w_i'}{4+(ib)^2-k_i w_i}
 +\frac{s}{1+s^2}+\frac{s}{R(R+B_i)}
 -\frac{bi}{(s+S_i)(s+S_i+bi)}
\]
where i here denotes the **angle** endpoint, \(R=\sqrt{1+s^2}, B_i^2=1+S_i^2,\ w_i=1-B_i/R\), \(k_i\le .083\) as in R180. On the segment this is in \([.743,.764]\), using \(.995\le s,S_i\le1,\ w_i'\le .504\); hence \(-.78\le\widetilde H_s(S,x)\le-.742\). The displayed formula for \(S^2D\) and these value bounds give \(-.015\le D\le.004\). Apply now (180.5), so \(-.33 b\le\widetilde H_x(S,x)\le.015-.12 b\) as partial derivatives. Differentiating \(S^2D\) with the above bounds gives
\[
 D'\ge -\frac{b}{.99}[.33-.742\cdot.497+.41+.109+.845+.015]>-.136 .
\]
The upper bound is negative since the positive contributions to \(S^2D'\) are at most \(.015+.39 b+.004 b\) while the \(v h_L^2/S\) term alone contributes at most \(-.819 b\). This proves (110.1).

## 3. Anchor amendment for the joint gradient

For the refined V109 assembly switch the interpolation weight **only** to
\(r=\min(1,[(z-.10)_+/.83]^2)\), retaining \(R=-2.4s(.93-z)_+\).
Now \(1-r\le1.61(1-z)_+\) since \(1.61\cdot.90-1-(.83\cdot1.61)^2/4>0\).
Thus the V109 bounds on the geometric \(L^2\) error and \(b^2\|R_h\|_F^2\) become
\(1.61\sqrt{1.15\cdot.01175+.0001}<.188\) and
\[
 (.10/(.495\cdot.955^2))
 \left[.905\sqrt{.12}+\sqrt{.45}(.8\sqrt{.01175/2}+.125\cdot.188)\right]^2<.0304.
\]
The clip, derivative and scalar budget of (109.1) is unchanged.

For this weight we prove \(Ef<.516\) by repeating §1 with
\[
 Y=.99-.10s,\ T=(.83s)^2,\quad
 d=.4985+.266(s^2-1)+1.88(s-1)^2(s+1),\quad j=-1.634(s^2-1)-.244,\quad g=2.461 .
\]
Insert .97 and 1.07 into the two cut lists respectively. The two columns have minima \(>.00088,>.0157\) on the lower branch (same zero), \(>.0097,>.00124\) on the upper branch. The vertex conditions still hold; on \(s\ge4\) the tail polynomial now has cubic coefficient .0009 and other coefficients about 4 exceeding 3.26. The expectation is at most \(.4985+b^2[1.88h-.266y-.6695L]\le.515426\). Thus (109.1) may use **.516** at the amended weight.
