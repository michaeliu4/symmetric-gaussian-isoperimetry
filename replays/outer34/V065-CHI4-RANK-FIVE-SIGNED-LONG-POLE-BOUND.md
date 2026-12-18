# V65. A signed normal–position adjoint at a long pole

Rank-five prospective contact scope only. All 70 polynomial endpoint checks independently passed in the Rank lane; the displayed bound does not itself close rank five. See also the [appendix](V065-rational-sign-replay.md), [initial R094 range](R094-CHI4-ADVERSE-NORMAL-CURVATURE-AND-SHORT-SUPPORT.md), and [short supports](S095-CHI4-SHORT-SUPPORT-BOUNDS.md).

## 1. Geometric point

Use R91's setting of a smooth compact centrally symmetric convex stationary core in rank five, ordinarily even volume-stable, with $H=u-b$, $u=x\cdot\nu$, $q=\operatorname{tr} A^2$, $E$ normalized Gaussian boundary mean. The following table applies whenever $b\in[b_0,b_1]$, $u\ge h$ and the circumradius $L\le9.3$. It proves **$L<L_*$** without a further conditional long-pole inequality.

|$b_0$|$b_1$|$L_*$|$h$|$\gamma$|$a_0$|$a_1$|$a_2$|
|---:|---:|---:|---:|---:|---:|---:|---:|
|0.5015|0.515|7.9|1.875|0.1081|0.06634|0.05524|0.06416|
|0.515|0.523|7.75|1.83|0.1108|0.06759|0.05575|0.06413|
|0.523|0.54|7.65|1.82|0.1137|0.06821|0.05699|0.06354|
|0.54|0.557|7.45|1.81|0.1179|0.06994|0.05794|0.06753|
|0.557|0.577|7.2|1.81|0.1227|0.07218|0.06117|0.06805|

Thus at the proposed $\chi_4$ contacts use R94 (unconditional upper radius only) and S83 for the $h$ column. The following argument itself uses no profile or mass assumption. It couples curvature to the actual longest coordinate instead of retaining only $Eq$: at a tall pole an appreciable signed alignment forces high support, and hence high curvature by the trace inequality. Crucially, no coordinate reflection symmetry or pointwise agreement of the coordinate signs is needed.

Suppose $L\ge L_*$. Choose a longest pole $Le$, $s=x\cdot e$, $z=\nu\cdot e$, $m=Ez^2$, $t=Esz$, $B=3-Eq$. R91 gives the directional inequality $t\ge b(1+2m)/B$ (including $B>0$). Recall the proof: for $T=E x\nu^\top$, $N=E\nu\nu^\top$, centered coordinate stability gives $BT^2\succeq b(T+TN+NT)$. Conjugate by $T^{-1}$ and invert the anticommutator with $I/2+N$ using integration of the exponential conjugations. Also $q\ge (u-b)^2/4\ge(1.81-.577)^2/4$ gives $t>.19$, and $t^2\le m(1-m+bt)$ by the coordinate drift, hence $m>.03$. By R94, $m\le 6/L_*^2$.

With $I=1+2m$, $B_0=2.3$ and $\epsilon=.0007$ use
\[
 t\ge bI/B_0+\gamma(Eq-.7)-\epsilon .
\]
Indeed the AM–GM error is at most $(\sqrt{bI/B_0}-\sqrt{\gamma B_0})^2\le\epsilon$; check at $bI=1.06 b_0,b_1(1+12/L_*^2)$ by squaring. The R71 rolling bound gives $u\ge\max(h,.12+(L_*-.12)|z|)$. Explicitly $u\ge L|z|+(1-|z|)/(L-b)$ from the interior tangent ball at the pole since $A\preceq (L-b)I$. Replace $b$ by $b_0$ and then $L$ by $L_*$ by monotonicity for $|z|\ge .1$; smaller $|z|$ are covered by $h$. In the opposite-sign sector $sz<0$ one has also $u\le L-2|sz|$, since $\sqrt{(L^2-s^2)(1-z^2)}\le L-|sz|$.

Put $y=s^2$ and define
\[
 f(s)=s/(1+.1y),\quad Q(y)=a_0+\frac{a_1}{1+.22y}+\frac{a_2}{1+2y}+3\cdot10^{-8}y^3,\qquad R(y)=Q+2yQ'.
\]
The Gaussian drift $D$ gives $Ds=-s+bz$, $Dz=-qz$, $|\nabla s|^2=1-z^2$. Alongside the scalar test $sQ(s^2)$ use the **signed** adjoint identity
\[
 E z\left[q f-(s-bz)f'+(1-z^2)f''\right]=E[zDf-fDz]=0.
\]
Consequently the following expression has nonpositive mean:
\[
 \mathcal P=\frac b{2.3}(1+2z^2)-\epsilon-sz+\gamma(q-.7)
 +Q(s^2)(s^2-bsz)-R(s^2)(1-z^2)
 +.112 z\,[q f-(s-bz)f'+(1-z^2)f''] .
\]
We show $\mathcal P>0$ pointwise. By simultaneous reversal assume $s\ge0$.

## 2. The half-strip $z\ge0$

The coefficient $\gamma+.112z f$ is positive. Substitute the lower value $q=[(\max(h,.12+wz)-b)^2-(b_1-b_0)^2/4]/4$, $w=L_*-.12$, and test only $b=b_0,b_1$. This suffices because the actual square lies at most $(b_1-b_0)^2/4$ below its endpoint chord. Put $\zeta=(h-.12)/w$ and multiply by
\[
 D_*=(1+.1y)^3(1+.22y)^2(1+2y)^2.
\]
Denote the resulting cubics on $[0,\zeta]$ and $[\zeta,1]$ respectively by
\[
 A+Bz+Cz^2+Fz^3,\qquad J+Y(z-\zeta)+X(z-\zeta)^2+W(z-\zeta)^3 .
\]
The notation $A,B$ here is local to these polynomial checks. We have $C>0$, $C+3z F>0$ for $0\le z\le\zeta$ and $X>0$, since $R\ge a_0-(a_1+a_2)/8>0$, $f'\ge-1/8$, $|f''|\le .6s/(1+.1s^2)^2<1$ and $\zeta<.24$. Also $W>0$ for $s>0$ since $W=.112D_*(fw^2/4-f'')$ and $f''/f\le .2$.

The following table gives a reproducible scalar coefficient certificate with only seven expansions per pressure endpoint. For a polynomial $P$ on $[l,r]$ of its actual degree $k$, take coefficients of $(1+x)^kP((l+rx)/(1+x))$; on the infinite interval take coefficients of $P(.7+4x)$. Every coefficient strictly exceeds the indicated number simultaneously across all rows.

| polynomial | interval in $s$ | floor |
|---|---:|---:|
| $4AC-B^2$ | $[0,.3]$ | .0069 |
| $-B-2\zeta C-3\zeta^2F$ | $[.3,.7]$ | .027 |
| same | $[.7,9.3]$ | 2.86 |
| $J$ | $[0,.7]$, $[.7,9.3]$ | .016 |
| $Y$ | $[0,.7]$ | .47 |
| $4JX^3-18JYXW-Y^2X^2+4Y^3W+27J^2W^2$ | $[.7,\infty)$ | 159 |

For expansion by hand, the last three entries use
\[
 J=A+\zeta B+\zeta^2 C+\zeta^3F,\quad
 Y=B+2\zeta C+3\zeta^2 F+(\gamma+.112\zeta f)D_* (h-b)w/2,
\]
\[
 X=C+3\zeta F+D_*[(\gamma+.112\zeta f)w^2/4+.112 f (h-b)w/2].
\]
For any finite row the coefficient of index $i$ is $\sum_{j=0}^k P_j\sum_{m=0}^j\binom jm l^{j-m}r^m\binom{k-j}{i-m}$ with out-of-range binomials zero.

Indeed for $s\le .3$ we may drop $Fz^3\ge0$ in the first cubic, then use $4AC>B^2$. For $s\ge.3$ the first cubic decreases up to $\zeta$, so it suffices there to check $J>0$. For $s\le.7$ the second cubic has nonnegative coefficients and positive constant term. For $s\ge.7$ its discriminant is strictly negative and $J>0$ by the second interval check. The unique real root of the second cubic is then negative in the shifted variable, proving positivity.

## 3. Opposite signs

Write $a=|sz|$, $q_h=(h-b)^2/4$. At $q=q_h$ the expression for $z<0$ is bounded below by its strictly positive value at $z=0$. In fact the change is at least
\[
 a\{1-.112(q_h+1.6)\}+z^2(2b/2.3-.112b/8)>0 ,
\]
using $R>0$, $f\le s$, $|f'|\le1$, $|f''|\le.6s$. This finishes the case $\gamma+.112 z f\ge0$. Otherwise $a>.108/.112>.96$ and $s>.96$. We use
\[
 \big(.112a/(1+.1a^2)-.108\big)(8.8-2a)^2\le .8a.
\]
After clearing the denominator the gap is positive by the finite-interval coefficient rule on $[0,1.5]$; on writing $w=a-1.5\ge0$ it equals
$.269052-.509504w+2.427232w^2-.48896w^3+.0432w^4>0$,
as is seen by assigning $w^2/2$ to the first two terms and the rest to the last two. Since $q\le(u-b)^2\le(8.8-2a)^2$ and $s\ge a$, the whole $q$ term loses at most $.8a$. The remaining expression is at least
\[
 b/2.3-.0007-.7\gamma+s^2Q-R
 +a(1-.8-.112\cdot1.6)+z^2(2b/2.3-.112b/8)>0 .
\]
Here $s^2Q-R\ge-.02$ for $s\ge.96$: the rational terms are bounded below by $-(1-.96^2)(a_0+a_1+a_2)$ and the sextic summand contributes at worst $-3\cdot10^{-8}7^4$.

Thus the supposed long pole violates the averaged signed test. This bounds the circumradius; it does not by itself exclude a contact.
