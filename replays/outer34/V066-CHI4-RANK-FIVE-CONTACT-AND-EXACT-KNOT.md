# V66. The five-dimensional obstruction at the four-to-five ball switch

Independent Rank replay reproduced all 47,600 rational cubics, 22,426 discriminants, and 128 structural double zeros; Rank and Transport independently checked the analytic transfer. For the hypotheses see [S059](S059-REAL-EFFECTIVE-RANK-RADIAL-TRANSFER.md), [R094](R094-CHI4-ADVERSE-NORMAL-CURVATURE-AND-SHORT-SUPPORT.md), [S095](S095-CHI4-SHORT-SUPPORT-BOUNDS.md) (worker S83), and [V065](V065-CHI4-RANK-FIVE-SIGNED-LONG-POLE-BOUND.md). [Exact data and replay](V066-rational-sign-replay.md).

**Scope.** Consider a smooth compact centrally symmetric convex stationary core of rank $5$, ordinarily even volume-stable, in probability-normalized Gaussian measure. Write $m$ for its interior mass and $P$ for its Gaussian perimeter, $u=x\cdot\nu$ with outward unit normal $\nu$, and $H=\operatorname{tr}A$ for $A=d\nu$. Assume
\[
 \tau_{45}\le m\le\tau_{34},\qquad P=j_4(m),\qquad H=u-b,\qquad 0<b\le b_4(m).
\]
With the S59, R94, S83 and V65 inputs below, the only such possibility is a centered five-ball at $\tau_{45}$. This is a single-rank contact statement, not a full profile proof. The mechanism combines V65's signed coordinate obstruction at a long pole and V60's angular gain. At the exact knot the comparison takes advantage of the **different slopes of two explicit profiles** and has a double zero at the sphere. It cannot simply be replaced by uniformly positive numerical tests, since the sphere there really is an admissible contact.

## 1. Pressure and normalization

Use $F_i,\rho_i$ for the $\chi_i$ cumulative function and density, $r_i=F_i^{-1}$, $j_i(m)=\rho_i(r_i(m))$, $b_i(m)=r_i(m)-(i-1)/r_i(m)$. By S59's increasing hazard, $b\ge b_5(\tau_{45})>.5015$, while $b\le b_4(\tau_{34})<.577$. Indeed $j_4(m)/(1-m)\le j_5(v)/(1-v)$ where $b_5(v)=b$, and $j_4(\tau_{45})=j_5(\tau_{45})$. R94 first gives $r=|x|<9.3$; S83 supplies $u\ge h$ and V65 improves $r<M$ in the following rows.

|row|$[b_0,b_1]$|$M$|$h$|$\tau$|$\phi$ on powers $s^1,\ldots,s^6$|
|---|---|---:|---:|---:|---|
|1|[0.5015,0.515]|7.9|1.875|0.0333|0.7785, -0.4244, -0.1473, 0.3872, -0.22865, 0.04615|
|2|[0.515,0.523]|7.75|1.83|0.0352|0.7706, -0.39, -0.1566, 0.3313, -0.174, 0.0317|
|3|[0.523,0.54]|7.65|1.82|0.0401|0.76893, -0.36016, -0.20381, 0.35756, -0.17745, 0.03092|
|4|[0.54,0.557]|7.45|1.81|0.04348|0.75372, -0.36283, -0.14523, 0.27968, -0.13752, 0.02359|
|5|[0.557,0.577]|7.2|1.81|0.04477|0.74472, -0.36113, -0.1202, 0.2413, -0.11589, 0.01925|

In all cases set
\[
 t=r^2,\quad X=x-u\nu,\quad G=t-u^2,\quad D=(r+2)/3,\quad s=(r-R)/D,
 \quad L=r\rho_5(r)/c,\quad W=(F_5(r)-a)/c,\quad \omega=(m-a)/c.
\]
Here $R,a,c,p$ and an affine pressure function $d=d(b)$ are chosen as follows.

* Rows 1–2: $a=\tau_{45}$, $R=r_5(a)$, $\beta=R-4/R$, $p=R^4/50$, $c=j_5(a)/p$, $1.01<c<1.03$ with in fact $c>1.019$, $0\le\omega<.017$. Thus $L=r^5 e^{(R^2-t)/2}/50$, $W=\int_R^r L(y)/y\,dy$. Use $C=\phi'(R)/p$ and $d=\beta+(b-\beta)Y'(R)/p$. All primes in this note are derivatives with respect to $r$. In these rows $.98<C<1.05$, $0<Y'(R)/p<.41$, so $d<.511<b_4(a)$.
* Rows 3–5: $C=c=1$, $0\le\omega\le .617635-a$. Use the affine interpolant with endpoint values $d_0,d_1$ from Section 3. The values $(R,a,p)$ respectively are
\[
 (2.27,.6011051,.5377039),\quad (2.28,.6063551,.5349136),\quad (2.28,.6115989,.5320374).
\]
Here $j_4(a)<p$ and $d\le b_0-10^{-6}< b_4(a)<b_0$, so that $a<m$ by $b_4(m)\ge b\ge b_0$.

In either case
\[
 P/c-p+d\omega+10\tau(2C-1)\omega^2\le0 .\tag{66.1}
\]
Indeed $-j_4''=(1+3/r_4^2)/j_4>3$ on this arc, using $r_4\le2.045,\ j_4\le.538$; hence the quadratic cost is less than $3c\omega^2/2$.

## 2. The test

As in V60, let $E$ denote normalized Gaussian boundary expectation and $E_0$ angular expectation on the unit sphere. Radial projection gives
\[
 E_0 W=\omega,\qquad E_0 f=(P/c)E[uf/L],\qquad |\nabla_0r|^2=tG/u^2.
\]
By the even spherical gap $10$ and $\operatorname{Var}_0(\phi-W)\ge0$,
\[
 E_0[10(2\phi W-W^2)-20\omega(\phi-CW)-|\nabla_0\phi|^2]\le10(2C-1)\omega^2 .
\]
Combining this with (66.1) allows the following comparison. Define
\[
 M(f)=[1-bu+(1-5/t)u^2] f-G f'/r,\qquad
 J(u)=G/u+\frac{r(u-h)(r-u)(u-z)^2}{hz^2 u},\quad z=2.06.
\]
Thus $J$ is a cubic polynomial in $u$ (constant numerator vanishes before division), and $J(u)\ge G/u$. Put
\[
 \mathcal K=\{(0,1/3),(1/16,7/24),(3/16,1/4),(1,1/4)\}.
\]
For radial tests $Y,\eta,v$ with $v\ge0$ set
\[
\begin{aligned}
 Q={}& L-pu+duW+M(Y)+(r-u)M(\eta)+\eta G(KH-1/r)\\
 &+L\{v(\ell uH^2-H)-v'KHG/r\}\\
 &+\tau\{10u(2\phi W-W^2)-20\omega u(\phi-CW)-tJ(u)\phi'^2\}.
\end{aligned}
\]
Then
\[
 E[\min_{(K,\ell)\in\mathcal K}Q/L]\le0 .\tag{66.2}
\]
For the first line, the divergence contribution is $-L\operatorname{div}_\gamma\{[Y+(r-u)\eta]X/L\}$ using $K H=A(X,X)/G$ when defined. For the second line integrate $D_\Sigma u=H-uq$, $q=|A|^2$, against $v$ using $\nabla_\Sigma u=A X$, obtaining $E[v(uq-H)-v' A(X,X)/r]=0$. Since $\ell=q/H^2\ge K^2+(1-K)^2/3$, the minimum of the affine expression in $K,\ell$ with nonnegative coefficient of $\ell$ is bounded below by its minimum at the vertices of the lower polygon from the three tangent lines at $0,1/8,1/4$. This is the displayed list. If $G=0$ the choice $K=1/4$ suffices. The last line corresponds to the angular estimate with a nonpositive correction $-t(J-G/u)\phi'^2$. These signs give (66.2).

## 3. Explicit functions

In each block below, divide all entries by $10^{12}$. The first row is the polynomial $Y_0$ on $s^0,\ldots,s^{13}$, the second $\eta$ on the same powers, the third $v$ on $s^0,s^2,s^4,s^6,s^8,s^{10}$, and the last $k,d_0,d_1$. Use $Y=Y_0-k(b-b_0)$. The $d_i$ placeholders are ignored in rows 1–2 where Section 1 fixes $d$ instead.

```
1:
0 296965373119 52196282208 -356636125200 -161020749396 143435968223 -1217956817928 2636051715170 6380298704005 -24840293710806 31706280261895 -20227287367716 6540329146394 -856038297473
3440710671 52839388361 47052654903 -165864272577 146420708301 314619801683 1329881685770 -12483208516132 30898625716503 -38682444662684 27827731130050 -11658786555684 2644335634620 -250519446396
0 15829197333 134989116894 232359911437 181536753471 0
0 0 0

2:
0 294048347661 50554775619 -347417301294 -188103961060 67337367752 -559337170444 2243333669483 1777502512658 -12463937012235 17717391517469 -12036253215520 4097371487675 -562117863653
3689645783 51729939483 35202921391 -119510617506 116361559447 283729032250 127046619890 -6171460688128 17597655859945 -23660124847841 17981233862923 -7915934191667 1882465687023 -186812576620
0 16350310524 128349490516 0 263278177893 513889496960
0 0 0

3:
-721333513 289737185564 57423568324 -338107804469 -263753223056 91066170004 -102553608143 2103345571130 -332071047583 -8605773945616 14791514696583 -10990285523087 3956931814281 -564366035677
4505602549 47139738849 22316987801 -44110054823 16950960311 276974873748 -387569037012 -4070340299806 14662852814452 -21906515711822 17802175704260 -8225607889322 2031802798594 -208221778993
12708610 7951844565 207548064830 0 0 475023399573
0 516165176607 522999000000

4:
200167856 284586230414 60543886124 -366054253088 -291579093955 308481974602 118627607204 690432612252 101239427333 -4896426921769 8696178838948 -6831087679574 2609337436483 -394462910598
5043127429 42664324970 22615496401 4962375631 -53819856155 -188381960565 984911403999 -4242506079962 10668122876415 -15007225189797 12296207063038 -5850440132849 1497718543421 -159205367889
0 0 221257272006 0 0 589635021504
39130797853 531255722585 539999000000

5:
-1839777966 284995556030 64557075947 -363392262883 -256642984846 107082758834 213577143661 1448413962776 -1472658527283 -4092122840279 9715149215082 -8447614012451 3430563541431 -542288244807
4346371271 40975834644 26766492685 -44819714242 31711826566 247558916009 -923608267089 -1188454135868 8828696201884 -16030792148675 14757332629109 -7533309728273 2027884440289 -224338559851
0 3467177287 143201744697 0 0 837513776903
66432930474 544903456481 556999000000
```

All $k,v$ are nonnegative. The needed scalar bound is $Q\ge10^{-5}T$ with $T=(r-R)^2+G$ in rows 1–2 and $T=1$ otherwise. In the first two rows $Q(r,r)$ vanishes to order at least two at $r=R$, since $Y(R)=v(R)=v'(R)=0$, $\phi'(R)=CW'(R)$, and $d-\beta=(b-\beta)Y'(R)/p$ exactly offsets the derivative of the drift term. This double cancellation holds at every $b,\omega,K,\ell$. The bound and (66.2) will force $r=R$ identically, hence the asserted sphere.

## 4. Reproducible scalar check

Here are explicit finite coefficient instructions. They check a scalar certificate, not a geometric enumeration. The amount of arithmetic is substantial; this is an internal proof route with exact computer checks, not yet a short conceptual proof of the scalar inequality.

**Anchor.** For rows 1–2 use the rational value
\[
 R_0=2.266449363199976077080786644676,\qquad R_0<R<R_0+10^{-30}.
\]
To see the bracket, for $x=R_0+i\,10^{-30}$, $i=0,1$, the value $r_4(F_5(x))$ is within $10^{-36}$ of
$2.012212569191499423758474634924940531+i\,10^{-30}$.
Testing the two endpoints in the CDF equality and bounding $\rho_5(x)-\rho_4(r_4(F_5(x)))$ gives respectively $<-4.4\cdot10^{-33}$ and $>6.1\cdot10^{-33}$. Use single crossing for the identification. The row 3–5 radii $r_4(a)$ are respectively within $10^{-16}$ of
$2.01317979659696893,\ 2.02296882089260097,\ 2.03279821404159063$.
For these checks integrate $\rho_4(x)=x^3 e^{-x^2/2}/2,\ \rho_5(x)=\sqrt{2/\pi}\,x^4 e^{-x^2/2}/3$ through exponential indices 58–59 as lower/upper brackets (odd below, even above), using $\pi=16\arctan(1/5)-4\arctan(1/239)$ through degree 69 with error below $10^{-44}$.

**Polynomial comparison.** First replace $R$ by $R_0$ consistently in rows 1–2 (including $p,\beta,C,d,W$) and take their slightly enlarged upper endpoints $M+10^{-6}$. In all rows start with $Q-2\cdot 10^{-5}T$. It suffices to take both endpoints of the stated interval of $\omega$. At each pressure endpoint subtract also
\[
 \frac{(b_1-b_0)^2}{4}\,u(k+L\ell v).
\]
Indeed the coefficient of $b^2$ in $Q$ is exactly $u(k+L\ell v)\ge0$. The resulting two-endpoint test controls the entire pressure interval.

For $r$ in the radius interval, use centers $y=2,3,\ldots,8$ on the intersections with $[y-1/2,y+1/2]$, taking positive lengths only. In rows 1–2 **replace** the $y=2$ interval by two intervals, each starting at $R_0$ and ending at $h$ and $2.5$ respectively, both with center $y=R_0$. Direction matters at the double zero. In the next table column 1 is $y$; columns 2 and 3 supply $10^{28}g(y)$ and $10^{26}W(y)$ rounded to integers for rows 1–2, where $g(x)=e^{(R_0^2-x^2)/2}/50$. Columns 4 and 5 give $10^{28}g(y)$ and $10^{26}F_5(y)$ for rows 3–5 with $g(x)=\sqrt{2/\pi}\,e^{-x^2/2}/3$. Unused entries may be ignored.


```
R0 200000000000000000000000000 0 203881791545615418660120804 60058488662867615704137504
2 353086731312203539905683619 -14714490866919423413439401 359939776754587013003761336 45058404864721976739416886
3 28983123853879151204781843 28482284094172275901671824 29545656079586714504015685 89093584205022763873223991
4 875214503792134177371489 38509671361316409943264472 892201505099235678493830 99315592607757956900093935
5 9722754892846276607839 39167379936506629637256438 9911463431561984719388 99986066620881437382610522
6 39734676999270923397 39180954859430023939129743 40505885665488569913 99999905018910013749206775
7 59738670721008387 39181047814435068907187031 60898136055763956 99999999778074822248242035
8 33040525069198 39181048031957700197403221 33681807223579 99999999999819341094070130
```

Use the displayed divided entries as $g_0$ and $W_0$ (subtract $a$ from column 5 after scaling). The first two are exact at $R_0$; all other seed errors are less than one last unit by exponential indices 210–211, with integration as above. Set $g_1=-yg_0$, $g_j=(-yg_{j-1}-g_{j-2})/j$ through $j=23$ and
\[
 g_*=\sum_{j=0}^{23}g_j(r-y)^j,\qquad L_*=r^5g_*,\qquad W_*=W_0+\int_y^r z^4 g_*(z)\,dz.
\]
Substitute these polynomials for $L,W$ in the pressure-endpoint comparison. Multiply by $tD^{14}$ and set
\[
 u=r+(h-r)\frac{v_0}{1+v_0}.
\]
Multiply by $(1+v_0)^3$. The result is a polynomial of degree at most 84 in $r$ and at most three in $v_0$. On each directed interval $[l,w]$ substitute $r=l+(w-l)x$. Replace each monomial $x^j$ by its degree-84 Bernstein coefficient of index $i$, namely $\binom{i}j/\binom{84}j$, using zero when $j>i$. This gives one cubic $A+Bv_0+C_1v_0^2+D_1v_0^3$ per index. The following counts record the exact rational check:

| row | cubics | negative-discriminant tests | special zeros |
|---|---:|---:|---:|
|1|10880|3991|64|
|2|10880|4943|64|
|3|9520|5032|0|
|4|8160|3798|0|
|5|8160|4662|0|

For each nonspecial cubic $A,D_1>0$. Either $B,C_1\ge0$ or
\[
 B^2C_1^2-4AC_1^3-4B^3D_1+18ABC_1D_1-27A^2D_1^2<0.
\]
The unique real root in the latter case is negative. At indices $0,1$ of each directed interval starting at $R_0$ one has instead $A=0,\ B,D_1>0,\ C_1\ge0$; this is exactly the double zero. This proves nonnegativity including $u=h$ by continuity. Companion V66-replay gives the exact checks, including the signs of the seeds.

## 5. Error budget and return to the true knot

For real $x$ in the radius range, $|g^{(24)}(x)|\le( e^3/50)23!!$ in every row by differentiating the standard Gaussian characteristic function under the integral. The Taylor error on $|r-y|\le1/2$ is thus less than $1.3\cdot10^{-20}$, and less than $5.1\cdot10^{-20}(r-R_0)^2$ on the first two directed intervals of rows 1–2. The initial $g_0$ rounding propagates proportionally to the Taylor polynomial for $\exp[-y(r-y)-(r-y)^2/2]$; even its absolute coefficient sum at radius $1/2$ is bounded by $e^{4+1/8}$. Consequently the replacements of $L,W$ cost at most $10^{-15}$ each, or $10^{-15}(r-R_0)^2$ at the two special intervals. For clarity, $r<8$, $|s|\le2$, $|v|\le 1400,\ |v'|\le8000,\ |\phi|<24,\ |\omega|\le.017$; hence even $10^7$ bounds the sum of absolute sensitivities of the corrected numerator to $L$ and $W$ in the formulas above. On ordinary intervals in rows 1–2 we have $r\ge2.5$ and $T>.05$. The total replacement error is therefore less than $10^{-6}T$ in all cases.

For rows 1–2 it remains to transfer the estimate without losing the exact double zero. Write
\[
 \lambda=(R-h)/(R_0-h),\quad r=h+\lambda(r_0-h),\quad u=h+\lambda(u_0-h).
\]
Then $1\le\lambda\le1+3\cdot10^{-30}$, and $h\le u_0\le r_0\le M$. Let $Q_\lambda$ denote the true analytic formula under this substitution with $R=h+\lambda(R_0-h)$ in every occurrence, holding the physical pressure, vertex and $\omega$ fixed. The function
$\partial_\lambda Q_\lambda(r_0,r_0)$ vanishes together with its $r_0$ derivative at $r_0=R_0$, by the algebraic cancellation from Section 3 at every $\lambda$. A uniform crude bound is
\[
 |Q_\lambda|\le10^{14}
\]
on the polydisk of radius $.001$ in $\lambda$ and $.01$ in $r_0,u_0$ about the above real domain. Indeed $|r|,|u|<8,\ \Re r,\Re u>1.7,\ |s|<2,\ |ds/dr|<1.1$, $|p|>.5$, $|g|<1$, and $|W|<10$ by integrating $z^4g(z)$ on the straight segment from $R$ (its modulus is bounded there by $e^3(\Re z+.02)^4 e^{-(\Re z)^2/2}/50<1$). Hence the coefficient bounds $|Y|,|\eta|<10^6$, $|Y'|,|\eta'|<10^7$ and the displayed test bounds suffice. The same bound holds on the diagonal with one variable $r_0=u_0$. By Cauchy's inequalities the derivatives $\partial_\lambda\partial_{u_0} Q_\lambda$ and $\partial_\lambda\partial_{r_0}^2 [Q_\lambda(r_0,r_0)]$ are bounded by $10^{19}$ and $2\cdot10^{21}$ respectively. Therefore the change is bounded by
\[
 3\cdot10^{-30}\big(10^{19}(r_0-u_0)+10^{21}(r_0-R_0)^2\big)
 \le10^{-8}[(r_0-R_0)^2+r_0^2-u_0^2].
\]
Meanwhile $T\le1.001[(r_0-R_0)^2+r_0^2-u_0^2]$. This leaves the claimed $10^{-5}T$ lower bound, completing the conditional rank-five exclusion.
