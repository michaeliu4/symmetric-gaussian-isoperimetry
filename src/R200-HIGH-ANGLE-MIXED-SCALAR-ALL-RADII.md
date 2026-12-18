# R200. Mixed-principal scalar comparison at all radii for x>.50

Use V120, T150 with R179, R198 and R199. In particular \(b\in[.10,.15],\ b/2\le a\le b,\ da^2\le1.38,\ B=ab,\ f_*=.49+.22(\sqrt{1-B}-1)\), with \(x=\sum\alpha_i^3,\ \sum\alpha_i^2=1,\ z=a\sum\alpha_i\). The clipping threshold is \(L=2.875,\ \delta=s^2+bxs-1,\ d_L(t)=1-b\min(L,t)\).

Take V120 low fields, in particular
\(sP_L=p_0+D(.24)\min(s^2,1),\ -.035\le D(.24)\le-.010-.100b\).
For the high fields set \(t_H=\min(s,2.5),\ E=t_H-.075t_H^2\) and
\[
 f_H=.32+.67s,\quad h_H=1.28-.335E,\quad
 P_H=.67^2s+.335^2E .
\]
This couples the h slope to the pressure denominator: \(P_H'\ge(f_H')^2+(h_H')^2/(1-.15s)\) before 2.5, with h constant thereafter. Use \(\beta=\operatorname{clip}((z-.15)/.78,[0,1])\), \(\rho=\beta^2(1.18-.18\beta)\) and blend \(f=\rho f_L+(1-\rho)f_H\) and analogously h, P.

**Claim.** For every \(s>0,\ x>.50\) and \(j_F\le.355x(x^{1/3}-x)\), in particular the proposed .352 hinge price,
\[
 \begin{split}
 4(1-Y_\alpha)&-h^2[s^2-1+bxs^3/d_L(sx)]-\delta sP
 +(s^2-1)(f^2-f_*^2)+2Bf_*(f-f_*)\\
 &+2(f-.5211(sz+B))_+^2
 -2.4bs^3(.93-z)_+(zx-a)-bs^3j_F\\
 &> W G+.19(x-b)^2+.003{\cal D}+{\cal T}+.077s(s-L)_+ .
 \end{split}                                                        \tag{200.1}
\]
Here W is T150's .10 row through \(1/\sqrt2\), then zero. The knot right endpoint is above b, so the displayed price covers T150's squared angular distance. This is **only** a pointwise scalar conclusion; the other angles, means, clipping charges and gradient inequalities are separate.

## 1. Eliminating two parameters geometrically

We shall use
\[
 z\le.851,\quad x\le X=\min(1,.5+1.261(.851-z)),\qquad
 a\ge A=\begin{cases}.05&z<.70,\\ .15-1.10(X-x)&z\ge.70.\end{cases}
\]
Indeed V102's two-point cap as in V112 gives, for \(z\ge.4544\),
\[
 x\le X_0(a,z)=
 \frac{az(3M-2z^2)+(M-2a^2)(M-z^2)^{3/2}/\sqrt{M-a^2}}{M^2},\qquad M=1.38,
\]
since the other case \(x\le a/z\) would be impossible. This increases in a: the numerator derivative is
\(z(3M-2z^2)-a(3M-2a^2)[(M-z^2)/(M-a^2)]^{3/2}\).
For \(z\in[.70,.851]\) it exceeds \(M^2/1.10\) already by taking the first term at .70 and second at \((a,z)=(.15,.70)\).
Use \(X_0(.15,z)\le.5+1.261(.851-z)\) up to .851, and \(X_0(.15,z)<.5\) from there. Clearing the square root exactly as V112 with cuts \(.4544,.70,.81,.84,.851,.875,1.175\) gives degree-three and degree-six Bernstein minima \(>.608,>.00017\), respectively. Finally for \(z<.15\) replace z by .15: this keeps all fields, decreases the positive square and increases \((.93-z)(zx-a)\).

## 2. A scalar lower test

Bound \(4(1-Y_\alpha)-WG\) below by F as follows. With R177's \(P_4(s,b)\) at the original normalization \(b/.065\) use, up to 2.1,
\[
 F=P_4(s,b)+\frac{2(.30b-.0225)}{9(1+s^2)}
 -.00015{\bf1}_{s<.70}+
 (.59-.26s)(x-.50){\bf1}_{1.4\le s\le2.1}+\Omega.
\]
For \(z\ge.745,\ 1\le s\le2.1\), take \(\Omega=(c-.019)/s\), c the last applicable R199 bound at z, including the .56 term for \(s\ge1.4\); elsewhere take \(\Omega=0\). This uses R196 or R199 on the very same chord difference. For \(s>2.1\) use \(1.57+.74(s-2.1)\) up to 2.5, then \(1.87\) up to 3 and \(2.1\) beyond. These follow directly from R198: take both endpoints of b and compare each node j to the indicated affine lower bound, ignoring the positive correction in the tail. For \(s\le2.1\) compare \(P_j-P_4\), clearing the product of denominators; on \([1.4,2.1]\) bound \(j^{-1/2}-.50\) by .50,.207107,.077351 for j=1,2,3. The seven natural-degree Bernstein minima after clearing (ordinary powers of \(s-3\) beyond 3) on successive intervals with cuts \(0,.70,1,1.4,2.1,2.5,3,\infty\) exceed \(9\cdot10^{-7},.024,447,382,35,146,1.89\), excluding the tautological \(j=4\) comparisons.

Replace the two mean terms involving \(f_*\) by \((s^2-1)(f^2-.49^2)+Q\), where
\[
 Q=\begin{cases}
 .0225\cdot.1084(s^2-1)+.02205(f_L-.49),&s<1,\\
 Ab[.1077(s^2-1)+.974(f-.49)],& s\ge1.
 \end{cases}
\]
Indeed \(.1077B\le.49^2-f_*^2\le.1084B\), \(.4875\le f_*\le.49\), and \(f\ge f_L\). Replace B in the centered square by .0225 and remove the positive part, since \(f_L>.5211(.851s+.0225)\) by its linear pieces. Replace a by A in the support term. Replace \(j_F\) by \(.237(1-x)\) for \(z<.626\), by .0526 otherwise, by tangent concavity of the cube root or \(\max x(x^{1/3}-x)=4/27\).

Set \(P^\#=\rho p_0+(1-\rho)sP_H,\ D_0=.01+.10b\). Then
\[
 -\delta sP\ge-\delta P^\#+\rho\begin{cases}
 s^2[.035(s^2-1)+bxsD_0],&s<1,\\
 \delta D_0-.1sx(b-.15)^2,&s\ge1.
 \end{cases}
\]
In the first line the two terms have opposite signs; this only uses the corresponding separate bounds. Replace \(d_L(sx)\) by \(1-bxs\) for \(s\le L\) and \(1-bL\) above L. For \({\cal T}\) use .02 times the fourth power up to 3 and .11s beyond; for \({\cal D}/(1+s)\) take \((1-s)^2+.075^2\) below 1 and \((s-.925)^2\) above. The resulting lower bound on the difference in (200.1) is separately concave in x and b: the only positive quadratic in b remaining below 1 has coefficient at most .1 and is absorbed by \(-.19(x-b)^2\). The pressure fraction occurs with a minus sign. Thus it suffices to use endpoints \(x=.50,X,\ b=.10,.15\); these are polynomial tests, not endpoint feasibility assumptions.

## 3. Short rational sign checks

For \(s\ge1\) put \(t=s^{1/4}\). In the upper estimate on \(p_0\) drop the delay term until 1.025; beyond replace its coefficient by \(-.0069854\), greater than the actual negative coefficient by raising to power 200. In all cases the combined coefficient of \(s^{.155}\) remains positive. Use
\[
 s^{.155}=t^{.62}\le B_0(.38+.62t/t_0)
\]
where \((t_0,B_0)=(1.04,1.024615),(1.147,1.0887529),(1.32,1.1878343)\) up to 1.4, from 1.4 to 2.1, and after 2.1, respectively. These are tangents rounded upward by checking \(B_0^{50}\ge t_0^{31}\).

For reproduction, use \(t=s\) below 1. Clear the lower difference by multiplying by:
* the chosen denominator of the pressure fraction;
* \(t^6\) for \(s\ge1\);
* for \(s\le2.1\), the factors \(1+s^2\), and \((1+s)^7\) only on the right branch of \(P_4\); when \(\Omega\) is used additionally \(s\) below 1.4 and \(s^3\) from 1.4.
Use standard Bernstein coefficients at the resulting polynomial's own degrees on the t and z intervals, with ordinary power coefficients from the left t endpoint on the last unbounded interval. The z cuts are \(.15,.851-.5/1.261,.626,.70\), all first-column entries of R199, and .851; only for \(s\ge3\) insert .25,.35. Round lower and upper t endpoints outward to multiples of \(10^{-8}\). Here are lower bounds for all coefficients over the four endpoint tests, grouped by s:
\[
 \begin{array}{c|rrrrrr}
 \text{left endpoint}&0&.70&1&1.025&1.25&1.4\\\hline
 \text{lower bound}&.050&.0236&18&19&40&62\\
 \text{left endpoint}&2.1&2.5&2.875&3&5&10\\\hline
 \text{lower bound}&.0188&.758&.075&.53&8.76&0
 \end{array}
\]
On the last interval the constant term in the unbounded variable has strictly positive z coefficients, which suffices. The optional replay gives the rational identity checks. The proof exhausts the entire continuous x, support, pressure and radius domains without discretizing any of the candidate hypersurfaces.

Correction R200a. The early replay script exchanged .235 on h_L and .237 on J. The corrected replay with h_L coefficient −.235 and hinge .237(1−x), as in V120 and the proof above, changes the two displayed minima at .70 and 2.875; both remain strictly positive. The scope and formulas otherwise do not change.
