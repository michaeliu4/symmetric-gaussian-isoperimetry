# V94 clipped Young gradient erratum

At \(L=4,\ d_4(y)=1-b\min(y,4)\), the normal-tangent term in the weighted Young calculation gives the gradient multiplier \(1+b\kappa_i/d_4(\kappa_i)\), **not** \(1/d_4(\kappa_i)\) when \(\kappa_i>4\). The undifferentiated terms and \(D_L\) in (94.1) are unchanged. This is also clear from \(Z_h=E[hA^2+\nu\otimes A\nabla h]\) and the pointwise weight \(Ad_4(A)\).

- In V100/V101/G142/G143 the bound for \(s>1\) already controls the larger multiplier, since \(1+by/d_4(y)-1.06\le[1.06\cdot.065\,y-.06]_+/.74\) for \(b\le.065\). No prior angular or radial coefficient changes.
- T144 beyond \(s=4\) now uses \(1+.065s/.74\) in its replay and proof. Author and independent Variations and Geometry replays preserved every rounded floor; for the stronger denominator-free tail choice the six determinant minima begin .4878456, .2679302, .06575958, .1100541, .1653887, .3575315. For \(s\le4\) the original coefficient is exact before the row relaxation.
- V105 is the correctly integrated comparison. This correction affects neither R143's separate dimension-ten proof nor R149's central proof, which do not invoke the clipped V94 derivative bound.
