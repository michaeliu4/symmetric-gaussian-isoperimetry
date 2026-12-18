# S082 (Stability S75). Sharper all-rank short supports on the χ₃ arc by retaining the physical range of the normal

For m≥τ₃₄ and P≤j₃(m) the pressure ratio p=P/m≤.85588. Take a smooth compact symmetric convex stationary core as in S74. The following uniform bounds hold in every rank independently of any upper support bound. For 0<b≤b₊ every supporting radius exceeds R, with integer data b₊, R, 10⁷(A₁,…,A₉):

    0.53 2.15   7763378 7470775 2470370 3854444 -17880222 55748803 -99000000 87237248 -30378443
    0.54 2.08   7200813 6316200 2256929 2436757 -16336016 55566104 -99000000 85439890 -28912967
    0.55 2   6563875 5293269 1084860 4572234 -18278138 46312472 -72392894 59278281 -19739995
    0.56 1.92   5967331 4246200 1608712 -783213 -554564 10297477 -29659846 32139981 -12518651
    0.57 1.86   5553819 3596393 1427422 -1136889 826221 5491463 -20530753 23922647 -9659129
    0.58 1.79   5073787 2956572 1450642 -3807104 11736760 -18580995 9208067 4626865 -4476998
    0.59 1.72   4615558 2416909 1144625 -3739723 13187517 -24508460 19279133 -3342268 -2008063
    0.604 1.64   4123341 1958795 -3928 2070574 -5759088 9511276 -13883461 12958820 -5055333

Use [G070](G070-SUPERHARMONIC-NORMAL-SHORT-SUPPORT.md)'s sign test with h≡0, so only the original S63 identity is needed. The point is that z=ν·e lies in [−1,1]; extending the quadratic to all z, as in the discriminant test, loses information near a tight pole. In G70 notation s=x·e, t=s/R, x=t² in the univariate expansion, a(s)=s(1+Σ A_i x^i). For s≥0, the bracket
    B=1+sa−a′+a′z²−(ba+p s M(s))z
is smallest at the positive choice of sign of z. Use b=b₊, p=.85588, and replace M by the [S081](S081-BALL-ARC-SHORT-SUPPORT.md) majorant with the last factor 6/5 increased to 7/5 since 2.15²/19<2/7. As in G70 the degree-11 coefficients on the two halves in x give a≥s, a′≥.72, 1+sa−a′≥.88t². The coefficient lower bounds on the two positive triangles together in the same G70 convention (split first argument at .5, second at .94 for P₊ only, degrees (11,13),(11,21)) exceed
    .00589, .00304, .00434, .00632, .00234, .00285, .00448, .00256,
respectively. Concretely, the expansion of the lower test B(Rt,tv)/t² is
    R²+v²−Rv(b₊+.85588 M_*(Rt))
    +Σ A_i{x^i[R²−b₊Rv+(2i+1)v²]−(2i+1)x^{i−1}}.
On the other triangle substitute x^i v^j ↦ y^i w^{2i+2−j}; these are the coefficients of the lower bound for B(Rzw,z)/z² with y=z². All claims follow by the binomial theorem. Thus for |s|≤R the integrand is nonnegative, strictly positive off the zero pair, contradicting its zero expectation.

Independent exact rational replay reproduced the eight triangle-coefficient sets (the final row minimum is >.00256544) and the univariate signs. No circumradius, additional reflection symmetry, or stability hypothesis was used; the mass/contact assumptions remain as displayed.
