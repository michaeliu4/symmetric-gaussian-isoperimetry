# S98k. T127 middle angular strip and entire first right shoulder

**Scope.** For the exact scalar normalization of T127 (127.1), the strict sign
\(\Xi>0\) holds on the union of
\[
 .35\le\alpha\le1,\quad .8\le s\le1.65;
 \qquad 0\le\alpha\le.35,\quad 1.2\le s\le1.65,
 \qquad 0\le b\le.06454.
\]
This is independent of the signed gamma interpolation and curvature cutoffs of S98g–i. It is just a scalar lemma, not a full-profile argument.

## ODE barrier
Put \(C=3/2,\ p=1+s^2,\ \psi(y)=(1+y)_+ e^{-y}\). For \(\alpha>0\) let \(Y=M_0\), where
\[
 M_j=\int_{\mathbb R}t^j(\pi^{-1/2}+(Cb/2)\operatorname{sgn}t)
 e^{-t^2/2-bt}\psi(\alpha st)^{1/\alpha^2}\,dt.
\]
At \(\alpha=0\) use the continuous Gaussian extension. The following is the T53/V46 ODE in this normalization. By scaling \(st\) to the integration variable, \(sM_j'=M_{j+2}+bM_{j+1}-(j+1)M_j\); all derivatives for \(s>0\) are justified by local Gaussian domination in that variable. Integrating by parts using multipliers \(1+\alpha st\) and \(t(1+\alpha st)\), the zero cutoff contributes nothing; the jump at zero contributes \(Cb\) in the first equation and zero in the second. Substitution gives
\[
 pM_1=b(C-Y)-\alpha s^2Y',\qquad \alpha s^2M_1'=-s^2Y-spY'+bs^2 M_1.
\]
Thus
\[
 0={\cal L}Y:=Y+\frac psY'+\alpha^2\left(-\frac{s^2}pY''-\frac{2s}{p^2}Y'\right)
 +\alpha b\left(\frac{s^2-1}pY'+\frac{2s}{p^2}(Y-C)\right)+\frac{b^2}p(Y-C).
\]
The endpoint \(Y(\infty)=0\) follows by domination. Also
\[
 Y(0)=\sqrt2 e^{b^2/2}-Cb^2\int_0^1 e^{(1-y^2)b^2/2}dy
 \le 1.414214-.75 b^2
\]
since \(e^{b^2/2}\le1+.502 b^2\). Hence any bounded smooth U with larger endpoint values and \({\cal L}U>0\) dominates Y: an interior negative minimum of \(U-Y\) is impossible by the strictly positive zero-order coefficient. The formula extends to \(\alpha=0\) by continuity.

## Two explicit supersolutions
Write \(x=s/(1+s)\), \(w=1-x,\ L=x^2+w^2,\ z=(\alpha-A)/(B-A),\ t=b/.06454\). For \([A,B]=[.35,1]\) and \([0,.35]\), respectively, take \(n=9\) and 7 and
\[
 U=10^{-10}\sum_{i=0}^n\sum_{j=0}^2\sum_{k=0}^1
 c_{i,2j+k}T_i(2x-1)T_j(2z-1)T_k(2t-1),
\]
where \(T_0=1,T_1(t)=t,T_{i+1}=2tT_i-T_{i-1}\). The matrices (rows indexed from zero) are below.

```
8636990075 -42763386 114037475 27745736 114869348 35657919
-7340834601 238851392 7156059 322091551 192257004 78737153
-1194561353 71970575 116799021 133584312 103377750 39139679
554715106 -40928218 -25671963 -14438206 -13722492 -17498781
-85844089 -78046148 -108309213 -98715961 -88398563 -46304559
-269023908 -72865892 -28640608 -132709748 -107340896 -46968977
-134171432 -50741528 -2232743 -121135707 -96951682 -30533537
-90382977 -22672046 -38678694 -77279311 -67944400 -11541868
-59936436 -3166681 -29518888 -32254031 -30505471 -1608280
-15502470 1619328 -4940446 -6888634 -6897993 -336146

19395544968 -10909447303 7959854428 -7860315380 6568802852 -6564081374
12577704439 -20000000000 14594719197 -14395565685 12061163475 -12061893363
14096884685 -15472459520 11188835831 -11111342444 9304281945 -9307706305
10507360672 -9959851766 7053104323 -7131315949 5951676284 -5958423006
5236075887 -5190810830 3562461003 -3704023001 3076155119 -3081599056
1903173804 -2092630372 1383929160 -1487455729 1227937647 -1225157140
509103315 -590878285 375777885 -419058469 343060037 -336960680
82629118 -91588433 55176467 -64781638 51522546 -48778979
```

Check the three polynomial signs below; all decimal coefficients are exact rationals.

1. \(U(0)-1.414214+.75b^2>0\).
2. The residual \(x L^2{\cal L}U\) equals
\[
 xL^2U+L^3wU_x+\alpha^2[-x^3w^4 L U_{xx}+(2x^3w^3L-2x^2w^5)U_x]
 +\alpha b[(x^2-w^2)w^2xL U_x+2x^2w^3(U-C)]+b^2w^2xL(U-C)>0.
\]
At \(x=1\) this requires \(U(1)>0\), i.e. the infinite-endpoint bound.
3. Put \(c=.455,\ \mu=.35\). On the three successive pieces \([.8,1],[1,1.03],[1.03,1.65]\) take the continuous \(h,k\) with \(h(1)=1.215,\ k(1)=.2692,\ h'=-.25,-.8,-.4\) respectively, \(k'=-(1+.089s)h'^2\). Set
\(H=wh,\ K=w^2k,\ J=\mu^2xw+2\mu c w^2-K,\ \Delta=w-b\alpha x\).
The following is exactly \(w^5\Delta\,\Xi\) with \(Y\) replaced by U, since \(\alpha s<4\). Here \(w,\Delta>0\).
\[
 (w^2-x^2)\Delta(wH^2-c^2w^3-xK)+(.307b^2-4(U-1))w^5\Delta
 -b\alpha x^2(1.015 x H^2w+Jw\Delta)>0 .
\]
Since \(U\ge Y\), this suffices.

## Rational arithmetic details
For 1 use degrees \((0,2,2)\) in the remaining variables after fixing \(x=0\); for 2 use \((n+7,4,3)\) on the four successive quarters of \(0\le x\le1\); for 3 use \((n+6,3,3)\) on x-intervals with successive endpoints \(4/9,1/2,103/203,6/11,33/53\) in the first case, just the last interval in the second. In all cases \(z,t\) range over the full unit square. The degree in b for 3 includes the cubic term from \(.307 b^2\Delta\). No mesh or integration evaluations are needed. For a monomial \(x^i\) on a box side \([a,e]\) of degree d the Bernstein coefficient at index j is
\[
 \sum_{v=0}^{\min(i,j)}\binom iv a^{i-v}(e-a)^v \binom jv/\binom dv.
\]
Take products in the three coordinates and sum linearly. Lower bounds for the minima, rounded down, are
\[
\begin{array}{c|ccc}
[A,B]&\text{initial}&\text{residual, all four quarters}&\text{target, all assigned pieces}\\\hline
[.35,1]&.000585&.00001754&.000002065\\
[0,.35]&.00246&.00007380&.000007107
\end{array}
\]
Positivity follows by the partition of unity. Companion S98k.py implements the formula exactly with rational arithmetic; S98k.out is its diagnostic output (only the displayed decimals are floating point).
