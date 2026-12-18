# R231. Uniform shoulder \(2.50\le s\le4\) for all angles at pressure through .22

This is a local scalar statement with explicit assumptions, not an assertion of an integrated contact exclusion. Take R230a's hypotheses with \(M=da^2\le1.33,\ 0\le m\le.514,\ .20\le u\le.224\), and R179 paired weights normalized as in R229; in particular \(C+\gamma/2\le.681,\ C-\gamma/2\le.470\). Use the raised blend origin .22 and threshold \(\theta\) of R230a, including the moving threshold on \(x<.38\). Let \(s^5W\) be at most \(2,.85,.135\) respectively on \(x<.38,\ [.38,.50],\ (.50,1]\). Take V147 fields at these radii, allowing \(D\le0\) at \(x<.38\) and \(D\le-.045\) otherwise, or just the componentwise bounds below. Use the full \(1-bL\) denominator, **\(L=2.10\)**. Then the left side of (210.1) exceeds
\[
 WG+.19(x-u)^2+.003\mathcal D+\min\{.02(s-1)^4,.11s\}
    +.111s[s-2.10(4-x)/3]_+. \tag{231.1}
\]
This last debit uses V147 clipping once, under its operator norm bound .111. In combination with R230a this covers all \(s\ge2.50\) (switch the cap to 1.10 at 4). As in R221, one may replace the first, second and fourth charges together by the corresponding nonlinear angular and radial alternatives, since \(|d|\le.80\) for the signed distance to the active interval. This is not an additional price.

**1. Lower support.** At fixed signed t the product is nonincreasing with s. At \(s=2.50\) use R229 at \(x\ge1/2\), evaluating its right polynomials at \((s-1)/(s+1)=3/7\), and both b endpoints by concavity. Lower bounds at the four consecutive nodes of indices \(1,2,3,4\) are \(1.86233,1.87608,1.88013,1.88088\); hence \(4(1-Y_\alpha)>1.862\) on this side. For \(x\le1/2\), use the R212 split at x=1/4. Its favorable integrands here have constants \(1.6(.681),1.6(.470)\), exponents \(-.08y^2-.08y,-.08y^2+.088y\) outward and inward. The corresponding outward upper bounds at \(x=1/4,1/2\) are \(1.31034,1.41609\); inward at \(0,1/4\) they are \(.93520,.82699\). Thus \(4(1-Y_\alpha)>1.754\). These are exactly the same Taylor moments, including the positive-exponent remainder and omitted tails, as R212.

**2. Support ceiling and scalar.** As in R212, for \(Z=\min(z,.96)\ge.22\) bound x by
\[
 U=\begin{cases}1-1.06(Z-a)^2 & Z\le.50,\\
 .838-.87(Z-.60)-.72(.22-a)& .50\le Z\le.70,\\
 .566-1.24(Z-.85)-.975(.22-a)&.70\le Z\le.96 .
 \end{cases}
\]
This is needed only on \(x\ge.50\), where \(\theta=.96\) is fixed. In R212's notation ordinary Bernstein coefficients of \(T=1.33^2U-aZ(3\cdot1.33-2Z^2)\) and \(T^2(1.33-a^2)-(1.33-2a^2)^2(1.33-Z^2)^3\) are respectively \(>1.237,.864,.306\) and \(\ge0,>.0171,>.00862\) on the stated intervals and \(.10\le a\le.22\). Below \(z=.22\) clip up to .22 and take \(U=1\). For \(x<.38\), replace z as in R230a by \(.22+.74\beta\), dispensing with that angle ceiling. At \(z\ge\theta\) use the pure low field and omit both the zero displacement and the positive square. Otherwise use \(m=.514,\ B=.0484\) in the centered square; the argument stays positive since \(f\ge.65s-.17965>.514(.96s+.0484)\).

Take the R212 secant and rounded tangent bounds for the low fields, subtracting .045 from the upper bound on \(sP_L\) when \(x\ge.38\); explicitly \(f_L\ge.65s-.17965,\ h_L\le.469-.084(s-2.5)\), and before subtraction use
\(sP_L\le js^2+.210[1.18+.086(s-2.5)]-.26[.277-.156(s-2.5)]\).
For the high component use \(f_H\ge.345+.735s,\ h_H\le.70\) through 2.65 and \(\le.68\) thereafter, \(sP_H\le.735^2s^2+.193s\). Use nonnegative h and subtract at least \((.20-.08r)r(1-r)s\) from the blend of \(sP\) by \(r^5\le r\). As in R212, take \(b=.22\) in the adverse terms, omit \(2Bf_*(f-f_*)\), and take \(f_*^2=.49^2,\ S=.896\) in the remaining terms. Note \(xz\ge a\); the shift in z still bounds the adverse displacement.

Charge \(WG\le.119,.051,.008\) on the three angular intervals by \(V\le4/27\). Charge \(b\nu J\le.01116\) by R212, except at \(Z\in[.22,.50]\) and \(x>.50\) where instead use the affine \(b\nu J\le.05016(1-x)\) by R210. For the angular height take \( .19[(x-.20)^2+.011\,{\bf1}_{x<.38}]\). The remaining difference is concave in x, so evaluate its endpoints \(0,.38\), \(.38,.50\), \(.50,U\) respectively (the last pair is harmless where \(U<.50\)). Clear the tail maxima as in R212, with cuts \(2.50,2.65,2.85,4\). Ordinary Bernstein coefficients in \((Z,s,a)\) at collected degrees on the indicated boxes have the following strict lower bounds, columns in order of the three x intervals:
\[
\begin{array}{c|ccc}
 .22\text{–}.50&3.78&3.08&.0573\\
 .50\text{–}.70&1.47&1.01&.0347\\
 .70\text{–}.96&.359&.254&.0287\\
 \text{pure low}&.340&.356&.507\\
 \text{clipped up}&7.37&6.62&2.06
\end{array}
\]
The rational companion gives the exact polynomial operations. These signs establish (231.1).