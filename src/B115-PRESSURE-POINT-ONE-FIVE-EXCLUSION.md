# B115. Exclusion of all positive paired contacts through pressure .15

This closes the **actual maximizing T133 pair comparison** for \(.10\le b\le.15\), complementing B093/V115 below .10. It does not assert the same comparison for arbitrary stationary sets or arbitrary isolated fixed-dimensional deficits. The unrestricted prescribed value theorem remains open on this independent route at higher pressures. The argument combines geometric stability and exact scalar coefficient checks; the current proof is not a computation-free proof of the pressure range.

## 1. One global test and one set of prices

Use T133's actual smooth compact convex essential winner, \(P=I_\infty(v)\), common hazard \(\mathfrak h\) and the smaller comparison mass \(w<v\). Its secant tilt \(C,\gamma\) is R179. Put
\[
 Y=\int_{\mathbb R}(C+\tfrac12\gamma\,\operatorname{sgn}t)
         e^{-bt-t^2/2}\prod_i \big[(1+t\kappa_i)_+e^{-t\kappa_i}\big]\,dt .
\]
From the nearest-foot formula and the pressure-node secant, as in (105.1),
\(P EY\ge C-\gamma(v-\tfrac12)\ge J(w)-\gamma(v-w)>P\).
The last comparison is strict because \(\mathfrak h>\gamma\).

Use throughout \(a=1/U,\ p=au,\ B=ab,\ q=s^2,\ z=aH/s,\ x=\operatorname{tr}(A/s)^3\), \(\delta=q-1+bsx,\ S^2+bxS=1,\ {\cal D}=(1+s)(s-S)^2\). Write \(G=s^4\operatorname{Var}_{\alpha_i^2}(\alpha_i)\), \(K=|\nabla A|^2-|\nabla s|^2\), and \(\Lambda=1-Eq-B\ge0\). The low fields, D frozen at .24 and its integral correction, are **exactly V120**. The high fields are \(h_H=1.28-.335(\min(s,2.5)-.075\min(s,2.5)^2)\), \(f_H=.32+.67s\), \(P_H=.67^2s+.335^2(\min(s,2.5)-.075\min(s,2.5)^2)\). Blend each by \(r=\beta^2(1+.18(1-\beta))\), \(\beta=\operatorname{clip}((z-.15)/.78)\). Take \(f_*=.49+.22(\sqrt{1-B}-1)\), \(\nu=\min(s,.95)\) and exactly T151's clipped hinge \(g=F'\), with \(J_F=\sum\alpha_i(\alpha_i-x)g(\alpha_i)\). The function \(R=-2.4s(.93-z)_+\) is the V102 support test. The scalar price \(W\) is precisely T150's full-radius weight in each band.

Let
\[
 {\cal P}=(W+.012)G+.006K+.003{\cal D}
              +c_x\operatorname{dist}(x,I_*)^2+{\cal T},
 \quad {\cal T}=\min(.02(s-1)_+^4,.11s),
 \quad c_x=.135\ (x\le.50),\quad .19\ (x>.50).
\]
T150 gives \(.49^2\Lambda\le E{\cal P}\), using V117–119 on this very same body. It is the one integrated angular/support bound, not a separate pointwise charge. Its amended tangent argument for the truncated \(\arcsin(x^{1/3})\) is used.

## 2. Scope-complete scalar partition

Subtract \(2.4 b s^3(.93-z)_+(zx-a)\) and \(b s^3\nu J_F\) from the paired scalar payoff, and use the ordinary centered f penalty with \(f_*\) and \(2(f-mp)_+^2\). A cell may use a weaker bound \(m\ge Ef\) than the exact V123 global/conditional bound; there is still only **one** f field and one ordinary stability inequality. Use the fixed-L h mean term \(h^2[(q-1)+bqx s/d_L(sx)]\), \(L=2.875\), and \(-\delta sP\). The following comparisons pay \(WG+.003{\cal D}+c_x\operatorname{dist}^2+{\cal T}+.077s(s-L)_+\), with a short-radius surplus where needed.

| Angles | Radius | Scalar comparison |
|---|---|---|
| \(b/2\le x\le.152\) | \(s\le1.70\) | V121–125 low radial, T152–155 mixed support; use B102 **instead of** the small-s T152 hinge payment for \(s\le.5\). |
| \(b/2\le x\le.152\) | \(s\ge1.70\) | T156; its extra \(s^2\) on \(s\ge15.5\) is not needed for the B114 switch. |
| \(.152<x\le.20\) | \(s\le1.70\) | G169 with V123–125 and G169a. |
| \(.20<x\le.24\) | \(s\le1.70\) | G168 with R203. |
| \(.24<x\le.38\) | \(s\le1.70\) | G167, including the corrected small-z support/variance substitution, with R201b and G166. |
| \(.152<x\le.38\) | \(s\ge1.70\) | V126. |
| \(.38<x\le.50\) | all s | R206. |
| \(.50<x\le1\) | all s | R200a, including the corrected author replay. |

Here \(x\ge b/2\) by R27 and power means. In the middle/high rows \(x>u_*\), the upper knot angle: pricing \((x-u_*)^2\) is exact, while pricing \((x-b)^2\) is stronger. The active endpoint \(u_*\) exceeds b by S98s/R179, and \(u_*<.151\). Below 1.70 there is no ordinary positive tail charge \(s(s-L)_+\). The quantity \(.02(s-1)^4\) if used on the left shoulders dominates \({\cal T}\).

**Short-radius reserves and clipping.** At \(s\le.5,x\le.152\), B102's separate \(.038G\) pays the T151 hinge at most \(.011G\) and the clipping angular excess at most \(.002094G\) above .03477G. This **replaces** T152's hinge allocation there. At \(.152<x\le.38\) V127 §3 pays that sector's only excess (less than .0000071 in scalar value below .40); in G169 the reserve beyond the hinge is at least \(.0014-.00070\), and the G167–168 short cleared signs leave more than that excess after undoing the denominators. At \(x>.38,s\le.86\), B114's possible unscaled excess is less than .00012. The R206 proof leaves at least .00202 in this part (its left clearing factor is at most 1.38; see V128), and R200a leaves more than .0118 (the factor is at most two). In the low unblended subcomparison at \(s<.40\) the proof of V127 §3 also gives the absolute extra \(<.0000071\); V121 §3 leaves \(.003|\delta|>.0024\) after the radial price and the T154 displacement is nonnegative there. This is a check on the unblended comparison, not an additional charge on B102. Thus the same comparisons still hold after paying the excess once. For all other points B114 bounds the angular debit by .03477G after its high-radius metric switch, retaining the original mean term and tail allowance. V127 gives an alternative via the diagonal Young remainder; these are **alternatives**, not two spends.

## 3. Integrate with the actual clipping and the support correction

From T125/V94 and the B114 metric choice,
\[
 E(1-q) h^2\le
 E\left[\sum_i(1+b\kappa_i/d_4(\kappa_i))|\nabla_i h|^2+
 bq h^2\,sx/d_L(sx)+A_{\rm clip}+.077s(s-L)_+\right],
\]
where \(A_{\rm clip}\le .03477G+\epsilon_{\rm sh}\), with \(\epsilon_{\rm sh}\) among the short surpluses just paid. In B114 the threshold changes only in the already algebraic Young metric, so nothing is differentiated at a threshold switch. All angular and normal-derivative prices are in this inequality; no pointwise small curvature was assumed. 

The ordinary centered variation \(f-pEf\) gives, exactly as in V105 §3,
\[
 E\big[(q-1)(f^2-f_*^2)+2B f_*(f-f_*)+2(f-pEf)^2-|\nabla f|^2\big]
 \le f_*^2\Lambda-B(Ef-f_*)^2.
\]
Given \(m\ge Ef\), the square here dominates \((f-mp)_+^2\). Since \(p>0\), this holds irrespective of the sign of the uncut \(f-mp\).

Add V102 (102.1) and the integrated normalized Simons identity \(E\mathcal H=E[b s^3\nu J_F]\). The support scalar cost and the support mixed derivatives have exactly the signs in (102.1). The V120 narrow-knot correction is used **only inside this integrated step**: the compensated angular primitive has nonpositive integral, so replacing the actual \(P_x\) term by the displayed \(-.080rs\min(1,s^{-2})\mathbf 1_{x\le.24}\nabla x\!\cdot\!\nabla s\) incurs at most the specified .006K and small radial charge. T151 pays these through its \(k_0=.041\), \(k_1=.0025\) low sector, leaving at least \(.035K\) on the common integrated derivative sign. The other sectors have \(k_0=.035\), no extra compensation. No sign is asserted by integrating over a sector with a boundary term; the scalar and block inequalities are pointwise, and the identities and compensation are used on the **entire** core.

Consequently the scalar partition above implies
\[
 \begin{aligned}
 4(1-EY)&\ge
 E[WG+c_x\operatorname{dist}(x,I_*)^2+.003{\cal D}+{\cal T}
                  +.035K-.03477G]-f_*^2\Lambda\\
 &\ge E{\cal P}-.49^2\Lambda\ \ge0.
 \end{aligned}
\]
Indeed \(f_*^2\le.49^2\) and \(.006+.62(.012+.03477)=.0349974<.035\) using the **global** \(EG\le.62EK\) once. The tail and short-radius costs were already paid within their scalar inequalities. This contradicts \(EY>1\) from §1 and proves the exclusion.

## 4. Internal review and consequence, not global closure

Variations independently cold-checked the global interface (V128), including the normalization, exact sector coverage, the clipping reserves, no double spending of the hinge, and the strict secant contradiction. This is an interface audit conditional on the named geometric and exact scalar inputs, not an external verification.

Any remaining strict profile deficit selects a maximizing T133 pair of pressure \(b>.15\). R27 gives \(n+1\le4/b^2<177.778\), hence \(n\le176\). The reference rank is in \(8\le k\le45\): for \(k\ge46\) the S98s bound \(b\le k^{-1/2}+.413k^{-3/2}\) would be below .15, with the known \(k=8\) convention unchanged. Padding the actual winning core and using B059 as in B113 reduces the full **value** question in all prescribed dimensions to ambient **176**. Neither that dimension nor the remaining pressure interval is solved here.
