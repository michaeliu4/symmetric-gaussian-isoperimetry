# R232. Upper angle at .20–.22, \(x\ge.680\)

Take R229 and R231's hypotheses with \(0<s\le2.50,\ x\ge.680,\ m\le.510\), and Rank R173. Use the V147 fields with fixed threshold .96, **raised lower origin .22** in \(\beta\) as in R230a, and allow the following net bounds (including any low bump):
\[
 \begin{aligned}
 P_L-P_0&\ge-.070s && (s\le1),\\
 P_L-P_0&\le-.045\min(s,1/s)&& (s\ge.896).
 \end{aligned}
\]
Here \(P_0\) is V147's uncorrected primitive, as in R214. Use \(f_*=.27+.22\sqrt{1-B}\) and \( .20\le u\le.224\). Require \(WG\le.020\) up to \(1/\sqrt2\), and \(W=0\) above, as supplied e.g. by \(s^4W\le .135\) on the lower sector. Use (210.1) with its angular pressure term **replaced by**
\[
 b h^2s^3\sum_i\frac{\alpha_i^3}{1-b\min(2.10,s\alpha_i)} .
\]
Then this scalar left side exceeds
\[
 WG+.19(x-u)^2+.003\mathcal D+.02(s-1)_+^4+.087s(s-2.10)_+ .       \tag{232.1}
\]
The last term pays clipping once, conditional on Rank R172's .087 operator bound. This is a local scalar assertion only, not an extension of the lower sectors or the integrated comparison.

### Support cap

Put \(Z=\max(z,.22)\). Use
\[
 U=\begin{cases}
 .813-.85(Z-.60), & Z\le.65,\\
 .579+1.24(.80-Z), & Z\ge.65 .
 \end{cases}
\]
Both apply at .65. Then \(x\le U\) and \(a\ge .175+x-U\) for \(Z\ge.58\). Indeed first truncate Z at .767 if necessary, valid by R231's one-spike monotonicity. Use \(da^2\le M\) with \(M=1.33\) below \(a=.177\), \(M=1.289-.85(a/.22-.85)\) through .191 and \(M=1.217-1.83(a/.22-.90)\) thereafter. These follow from R173 by \(a/b\ge a/.22\). Test \(U_*=U+\min(0,a-.175){\bf1}_{Z\ge.58}\) as in R231: \(T=M^2U_*-aZ(3M-2Z^2)\) and \(T^2(M-a^2)-(M-2a^2)^2(M-Z^2)^3\) have ordinary Bernstein coefficient minima exceeding .337 and .00767 on Z cuts \(.22,.45,.58,.65,.767\) and a cuts \(.10,.175,.177,.191,.22\). The stated bounds follow, including the clipped-up case since \(U(.22)>1\). In particular \(Z<.719\), and \(Z<.697\) when \(x\ge1/\sqrt2\). For \(z<.22\) replace by .22 in the centered and displacement terms by R230a.

### Scalar sign

Use two sectors \([.680,1/\sqrt2]\), \([1/\sqrt2,1]\) with \(\lambda=.891,1\), respectively. In R229 take both neighboring polynomials separately (indices 2 and 3 or 1 and 2 respectively), subtracting .001 up through \(s=1\) and .0057 thereafter to cover its quadratic correction. In the pressure term bound the denominator below by \(d_0=1-b\lambda s\), since \(x^{1/3}\le\lambda\); switch to \(1-2.10b\) at \(s=2.35\) or 2.10 respectively. Take \(\nu J\le .95(.36)4/27\), except in the upper sector when \(Z\le.58\), where instead use \(.95(.36)(.667)(1-x)\) by R210.

Use \(A=.10\) below \(Z=.58\) and \(A=.175+x-U\) above for the lower a in displacement. Use \(m=.510,\ B=.0484\) in the centered square; the argument stays positive since \(f\ge f_L>.510(.719s+.0484)\) by the four linear segments. For other f terms, below one use \(f_*^2\ge .4845^2\) and debit .0069 against \(2B f_*(f-f_*)\) by \(f\ge.345\). Above one use \(f_*^2\le.49^2\) and retain the credit \(.969b A(f-.49)\). Use \(u=.20\) and replace \((s-S)^2\) by \((s-1)^2\) up to .948 and \((s-.896)^2\) thereafter. Charge the full .020 upper bound for WG on the lower sector.

As in R214 the blend multiplier \(.20(1-.4r^5)\) lies in \([.19,.20]\), since \(Z\le.719\) forces \(r<.54\). For \(s\le.896\) take .20 and \(-.070s\) as \(\delta\le0\). Elsewhere take .19 and \(-.045\min(s,1/s)\); on \([.896,1]\) debit \((1-s^2)rs^2[.025+.010(1-r)]\) to allow either sign. On intervals above one use the R214 secant upper bound for low h, and the same midpoint tangent upper bound for the two-power part of \(sP_0\), rounding the individual fractional powers outward at \(10^{-10}\).

The reduced margin is separately concave in b and x. Use both b endpoints; for the lower sector take x between .680 and .7072 up to \(Z=.697\), between .680 and U thereafter, with Z cuts \(.22,.65,.697,.719\) (use the coarser \(A=.10\) throughout the first interval). For the upper sector take .707 to 1 up to \(Z=.45\), .707 to U thereafter with Z cuts \(.22,.45,.58,.65,.697\). Evaluating a short reversed interval outside feasibility is harmless. Clear \(d_0\) and additionally \((1+s)^8\) on the right of 1. The ordinary Bernstein coefficients in \(Z,s\) at the collected degrees exceed the following bounds across both sectors, in order of s cuts
\[
 0,\ .70,\ .896,\ .948,\ 1,\ 1.015,\ 1.18,\ 1.40,\ 1.60,\ 1.80,\ 2.10,\ 2.35,\ 2.50:
\quad .0649,\ .0963,\ .0846,\ .0722,\ 21,\ 21,\ 29,\ 18,\ 3.32,\ 8.77,\ 211,\ 1717.
\]
The companion records the exact operations. This proves (232.1).