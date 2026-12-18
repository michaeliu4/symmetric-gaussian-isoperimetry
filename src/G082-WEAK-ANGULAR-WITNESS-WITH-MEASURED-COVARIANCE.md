# G082. Angular witnesses separated from the radial observable and the shape tensor

This is Geometry's G79 in the lane notes, building on [T093](T093-BALL-ARC-CONTACTS-RANKS-FIVE-TO-SEVEN-AT-0638.md), [V060](V060-FROZEN-KNOT-ANGULAR-COMPARISON-RANK-FOUR.md), and [G080](G080-ORIENTATION-RESIDUAL-AND-NEWTON-FLUXES.md). The displayed inequality follows directly from an exact variance square and the even angular spectral gap. At the hour boundary preliminary positive sampled margins near the next knot in ranks 5–7 suggested a possible use; the required continuous sign/aperture proof is not supplied and no further mass range is claimed.

## G79. Mixing the observable and the angular test (T92 × V60)

Retain the smooth compact centrally symmetric convex setting of G77, T92. Set \(W=F_n(r)-m_*,\ \omega=m-m_*,\ f=F_{n+2}(r)-c\), where c and \(m_*\) are arbitrary constants. For **any** \(C^1\) scalar trial \(\phi(r)\), \(\alpha\in\mathbb R,\ \eta>1,\ \gamma=(n+4)/(2(n+2))\), and \(a=\|S-UI/n\|_F^2\),
\[
 E_\sigma\left[
 2\phi(W-\omega)-(W-\omega)^2
 -\gamma\frac{\eta}{\eta-1}(\phi-\alpha f)^2
 -\frac{|\nabla_\sigma\phi|^2}{4(n+2)}
 \right]\le\frac{P^2(n+4)}{4n}\eta\alpha^2 a. \tag{79.1}
\]
Indeed the first two terms have angular mean at most \(\operatorname{Var}_\sigma\phi\), by the square of \(\phi-\bar\phi-(W-\omega)\). T92 bounds the variance by the gradient and \(\gamma\|\Pi_2\phi\|^2\). Use
\[
 \|\Pi_2\phi\|^2\le
 \eta\alpha^2\|\Pi_2 f\|^2 + \frac\eta{\eta-1}E_\sigma(\phi-\alpha f)^2,\qquad
 \|\Pi_2 f\|^2=\frac{(n+2)P^2}{2n}a.
\]
This is useful because \(\phi\), \(W\), and the exact tensor profile f can be deliberately different. Any upper bound \(a\le E D\) with \(E D\ge0\), in particular T92's linear trace bound, now gives a signed comparison with no U centering cost:
\[
 E[Q/L]\le0,\quad
 Q=u[2\phi W-W^2-2\omega(\phi-W)-\omega^2-\gamma\eta(\phi-\alpha f)^2/(\eta-1)]
 -\frac{tG\phi'^2}{4(n+2)u}-LP_+\frac{n+4}{4n}\eta\alpha^2 D,\quad P\le P_+.
 \tag{79.2}
\]
The reciprocal support term can be bounded below by replacing \(G/u\) with T92's cubic \(J_3\). For a weighted sum of such tests with total weight at most \(3/2\), if \(m_*\) is on the \(\chi_3\) arc, \(P=j_3(m)\), then the \(-u\omega^2\) cost can be omitted on combining with \(L-u[j_3(m_*)-p W]\) at \(p=b_3(m_*)\): the profile has \(-j_3''\ge3\), so the latter mean after division by L is at most \(-(3/2)\omega^2/P\). In all cases the unmodified (79.2) is enough with \(\omega\) tested at both endpoints by concavity. No fixed finite pressure exclusion is claimed here.
