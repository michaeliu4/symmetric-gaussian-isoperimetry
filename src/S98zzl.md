# S98zzl. A clipping coefficient below .095 through one-quarter pressure

**Scope.** Positive T133 maximizing contacts at \(.22\le b\le.25\), with the **tie information only** of B152 (\(b<.246\), \(17\le k_{\rm tie}\le21\)). Use R179, S98zzk, R247 and R180; these are all necessary estimates independent of the trial field here. Then
\[
 T<.360,\qquad Z\prec .300 I,\qquad Z\prec.744 M,\qquad S\preceq.744 F .
\]
For **any** nonnegative trial field h such that
\[
 q(h-1.05)_+\le.080 (s-1)^2(1+s),
\]
the regression of R167 satisfies
\[
 \boxed{\quad b^2\|R_h\|_{\rm op}^2<.095.\quad}
\]
This is a clipping cost, not a favorable pressure comparison. The aperture includes the T175/V161 blend with the stated .00315 upper lift on the low arm. The proof only needs upper bounds on h, not its derivatives or positive lower bounds.

## 1. Rank slope and variance

Retain S98zzk notation and put \(P=.246,\ C_*=2.198/5.12,\ D_*=1-C_*,\ J_+=.13021+.03512y\). R180 §4, and R179 above .935, give
\[
 da^2\le \bar d(y)=1.330-.70(y-.795)_+ .
\]
Indeed compare the affine functions at each end of their domains, splitting the fourth R180 row at .795. For \(y\le.665\) use S80. The simpler domain-restricted statement of each row is enough. Apply R247 to S98zzk §2 before using the negative square:
\[
 (D_*-.948J_+)T \le .40[\bar d(y)-1+P^2y].
\]
The coefficient exceeds .413. The quotient increases to .795 then decreases (both comparisons are linear-fractional), giving \(T\le.359425,\ L<.342\). Here \(L=\Lambda/b^2\). R180 §1 gives \(Q>.926\). By R166
\[
 z=\sqrt{J(s,s)}/b\le\sqrt{(.099+.242(.342))/.9375}<.441.
\]
Hence we may use
\[
 k_0=.360-.9375 z^2,\qquad H_0=.342+.585 z,\qquad v_0=(.585+z)^2/2.
\]
These respectively bound \(EK/b^2,H_*,\operatorname{Var}(s)/b^2\). In particular \(h_{\rm rad}=E(s-1)^2(1+s)/b^2\le H_*+y\left(1-m+b^2L/(1+\sqrt{1-B})\right)<.690\) by R166's \(m>.923\) and \(.342+.585(.441)+.077+.061(.342)/1.968<.690\).

## 2. Affine compression

For the operator step take
\[
 n_0=(4 k_0/3+P H_0)/1.6925,\qquad N=(2.374 k_0+P H_0)/1.6925.
\]
R179 §3 and S98zzk give
\[
 \mathcal Y\le n_0+
 \frac{1.11(1.221)^2+(1+1/.11)P^2 n_0 v_0/.926}{.924^2}<2.4.
\]
At .300 the R165 upper test for Z is at most
\[
 .246[.4725(1-.9375z^2/.72)(.633+.246(.548)(.585+z))+.849]<.300 .
\]
Indeed \(2.4(.4)>.62(.360)(.300)\). The degree-eight Bernstein minima of the two signs on \([0,.441]\) exceed .05795 and .00742.

Suppose \(Ze=c_*Me,\ |e|=1,\ c_*\ge c=.744\); use \(t=e^\top Ze,\ r=|Me|^2/t\). S98zzk's \(z_*\le .12070\sqrt{.342/.407}<.112\). Thus
\[
 r\le \frac{P[\ .40(\bar d(y)-1+P^2y)+.342J_+-.415(z-.112)_+^2\ ]}{c D_*(c-P y)^2}
 \le .396-.623(z-.112)_+^2 .
\]
For the part without z the maximum is at .795: before the meeting point its numerator increases and its denominator decreases; afterwards the derivative has sign determined by the negative slope \(-.40(.70-P^2)+.342(.03512)<-.243\), since \(2P[.40(\bar d-1+P^2y)+.342J_+]/(c-Py)<.206\). The maximum is \(<.39551\); the uniform coefficient being subtracted is \(>.62347\) at \(y=.5\).

Now \(S\preceq M,\ \|S\|\le.388,\ c_*\le.800\) by S98zzk. Use (K.1), \(\lambda=.165\), with
\[
 |Fe|/\sqrt t\le\sqrt{.396}+P\sqrt{.388/c}<.81,\quad
 \mathcal Q(\Phi,\Phi)/t\le2\sqrt{.396}(.81)+.074(.81)^2-.22/.80<.8 ,
 \qquad b^2 e^\top Se/t<.082.
\]
Young at .025 on \(b^2N\) leaves
\(.165^2[.8/2+.082/4+.81^2 P^2(.342)/.050]<.019\).
After the same secant bound and Cauchy at .157,
\[
 1.33\le .019+\frac{1.025 PN}{.471(.451)}
 \left[\frac{.451+.471P}c-r\right]
 +1.165^2\frac{(.926-P^2v_0)r/.843+P^2v_0(1-r)/.157}{.626}.
\]
At \(r=0,\ .396-.623(z-.112)_+^2\) respectively the degree-six Bernstein minima of left minus right on the three successive intervals cut at \(0,.112,.25,.441\) exceed
\((.612,.573,.561)\), \((.0223,.0119,.0161)\), a contradiction. This proves the stated Z and S compressions.

## 3. The price

For \(D=M-bZ\) use the endpoints
\[
 gb I\preceq D\preceq U I,\quad g=.471(1-.744 P),\quad U=2/(2+b)^2 .
\]
Indeed \(D\preceq M-bM^2\) by Jensen; the upper endpoint uses \(M\preceq I/(2+b)\) and monotonicity of \(u-bu^2\) over that interval. R167 gives
\[
 b\|R_h\|_{\rm op}
 \le1.05\frac{.744b}{1-.744 b}\frac{U+gb}{2\sqrt{gb U}}
       +.080 P^2(.70)/g .
\]
The first term increases since \(bU\) and \(1+gb/U\) both increase. At \(b=P\) the square of the right side is \(<.09424\). The conclusion applies to the one global regression at any subsequent curvature clipping thresholds, not to different regressions chosen in different regions.

In particular suppose \(h\le\max(h_L+.00315,h_H)\) where \(h_L=1.28-.155s-.235s^2\) up to 1, \(.89s^{-.70}\) thereafter, and \(h_H=1.28-.35(t-.125t^2)\) with \(t=\min(s,2.65)\). Above 1 both upper bounds are below 1.05. Below 1 the differences \(.080(s-1)^2(s+1)-s^2(h_{\rm arm}-1.05)\), including the low lift, have degree-six Bernstein minima \(\ge(.000376,.000482)\) on the low arm and \(>(.00760,.00591)\) on the high arm on the two intervals cut at .60. Thus the announced h assumption holds. Even if the .00315 is applied to the whole blend on \(.77\le s\le1.32\), both arms after this lift remain below 1.05 there by monotonicity.
