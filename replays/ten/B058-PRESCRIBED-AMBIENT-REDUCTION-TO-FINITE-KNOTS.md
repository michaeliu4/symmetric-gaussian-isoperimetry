# B058. The ordinary prescribed-dimensional value reduces to the adjacent cylinder knots

**Statement (reduction, not their comparison).** Write \(I_N\) for the ordinary centrally symmetric Gaussian perimeter profile in prescribed ambient dimension \(N\ge8\), in probability units. Write \(j_k(m)\) for the perimeter of the centered rank-\(k\) round cylinder whose round side has Gaussian mass \(m\ge1/2\), and \(J_N(m)=\min_{k\le N}j_k(m)\). Use the scalar crossing and ordering of the candidate envelope, the established external-to-this-reduction upper-mass contacts through \(\tau_{78}\) (in particular \(I_\infty(\tau_{78})=j_8(\tau_{78})>.549\) and the optimal rank fits for all \(m\ge\tau_{78}\)), and B038's ordinary half-pressure initialization. Let \(\tau_{k,k+1}\) denote the larger-side mass where neighboring ranks tie.

Then \(I_N=J_N\) at all masses **if and only if** it is so at the finite list \(\{\tau_{k,k+1}:8\le k<N\}\). In particular a positive gap must be detected at a knot inside the ambient rank cap. The proof does not assume every actual minimizer has convex side. It does not establish a new unrestricted fixed-dimensional value or equality classification by itself.

## 1. Half is not the maximum of a positive normalized gap

Put \(D=\tau_{78}-1/2<.075,\ \Delta=m-1/2\) and
\[
 g_N(m)=\frac{J_N(m)-I_N(m)}{1-8\Delta},\qquad 0\le\Delta\le D .
\]
This is continuous and nonnegative, and it vanishes at \(\tau_{78}\) because \(I_\infty\le I_N\le J_N\) with the rank-eight competitor available. For the same reason there is no gap in \(m\ge\tau_{78}\), by the inherited upper-mass results. By the ordered pairwise single crossings, the restricted envelope initially uses \(j_N\) and traverses the adjacent ranks in decreasing order as m increases. There is no intervening non-adjacent switch. B038 supplies
\[
 -I'_{N,+}(1/2)\ge b_N(1/2),\qquad -j_N'(1/2)=b_N(1/2)>0 .
\]
Thus if \(g_N(1/2)>0\), its right derivative is at least \(8g_N(1/2)>0\), so half cannot be a positive maximum. This step does not use sharp half value in the prescribed dimension.

## 2. A smooth positive maximum makes its own convexity available

Assume a positive maximum \(g_0\) is attained on an open candidate arc of rank \(k\ge8\). Let \(m_0\) be that mass, \(P=I_N(m_0)\), \(J=j_k(m_0)\), \(R_k=F_k^{-1}(m_0)\), \(b_k=R_k-(k-1)/R_k\). The smooth support from below
\[
             \psi(m)=j_k(m)-g_0(1-8(m-1/2))
\]
touches \(I_N\) at \(m_0\). First variation gives the signed pressure \(-b=\psi'(m_0)\), with \(0<b=b_k-8g_0<b_k<.38\); positivity is B038 and concavity. Because
\[
 -P\psi''(m_0)=(P/J)(2-b_k/R_k)<2,
\]
ordinary contact convexity **S4** applies within the original ambient dimension, with no padded stability. The larger side is convex and has a smooth compact convex factor after removing free axes. A rank-one factor would be a slab with pressure \(b\ge\operatorname{med}\chi_1>.67\), incompatible with \(b<.38\). Thus for \(U=E u\) on the factor we have \(U>b\) by positivity of mean curvature somewhere and convexity everywhere.

Apply the exterior comparison as in T132 §1, with \(x_k=1/R_k\) and \(D_{\rm ext}(x,b)\) its normal integral:
\[
 (1-m_0)/P\ge D_{\rm ext}(1/U,b),\qquad
 D_{\rm ext}(x_k,b_k)=(1-m_0)/J .
\]
Here \(x_k\le1/\sqrt 7<.378\), and \(-\partial_bD_{\rm ext}(x_k,\beta)>.247\) for \(0\le\beta\le b_k\) by the Gaussian first-two-moment bound in T132 §1. If \(U\le R_k\), monotonicity in x would give
\[
 (1-m_0)\frac{g_0(1-8(m_0-1/2))}{PJ}
    > .247 \cdot 8 g_0 .
\]
But \(P\ge I_N(\tau_{78})>.549\) by concavity and symmetry, and \(J\ge P\), so the left side is \(<1.66g_0\). This contradiction gives \(U>R_k\).

Now compare with \(\psi\) along the smooth dilation of this factor, parametrized by mass (its first derivative of mass is \(P U>0\)). The Gaussian second variation at mass parameter gives for \(v=u/U\)
\[
 -2-2\,\operatorname{Var}(v)+b/U=Q(v)
     \ge P\psi''(m_0)=-(P/J)(2-b_k/R_k).
\]
This would require \(b/U>b_k/R_k\), in contradiction to \(b<b_k\) and \(U>R_k\).

Thus no positive global maximum occurs at half, the far endpoint, or a smooth arc. It must occur at one of the listed knots. The proof uses exact scope: S4 is a consequence of a **smooth** lower profile contact and cannot be applied at the corner itself. At a positive maximizing knot T132's one-sided support comparison still forces effective rank \(\ge k+1\) for a smooth compact convex essential factor *if such a factor is present*; there is no unconditional rank statement there. Each of these finite knot prices remains a comparison to be proved or inherited. Symmetry transfers the conclusion about value to \(m<1/2\).

**Internal check.** Rank independently cold-read the right derivative at half, the candidate ordering (RANK-SCALAR-AND-ENVELOPE-MANUSCRIPT §2), the S4 gate in prescribed dimensions and the T132 convex comparison; rank one is excluded above. This is independent of the yes/no curvature sign at the knots.

