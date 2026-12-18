# T116. Pressure-vanishing central rigidity without a separate pressure-envelope argument

This extension uses [T41–44](T023-T041-044-ASYMPTOTIC-ROUNDNESS-INPUTS.md) as the relative rigidity input, rather than V43–44's full pressure-envelope theorem. It makes explicit what the signed proof says about the other orientation.

Take n→∞, v≥1/2 tending to half, actual prescribed-dimensional minimizers, choosing orientation so that the larger chamber has multiplier −b, b≥0, b→0. At equality of masses use either choice giving −b. Then the minimizing boundaries are eventually round cylinders (allowing full spheres) and the value is the proposed rank minimum.

Indeed apply T115 to the complementary orientation, now *without assuming U≥0*. All estimates through (115.3), including b=(2τ+λ)/3+o(λ)≥λ/4, were independent of that sign. The final polarization, with absolute values for U in the variance estimate, gives

    |1+λU|=o(1+λ|U|),

so λU→−1. In particular the larger chamber has positive mean support, b>0, hence S6 and the global splitting part of S4 give a smooth compact convex essential factor in some rank r≤n. Ordinary even volume stability holds on that factor by taking tests constant on the free factor and passing through Gaussian cutoffs. In this paragraph write U⁺, T⁺=E xνᵀ for the larger orientation in the essential space. The boundary covariance T in T114 has the opposite essential block and all its free-axis entries are zero. Thus

    λ U⁺→1,      tr (T⁺)²→1,      ‖(T⁺)²−λT⁺‖_F=o(λ).

The essential rank diverges since (U⁺)²≤r tr (T⁺)². R27's ordinary centered tests give T⁺≥bI/(3−Eq)≥(1/6−o(1))λI, with Eq→1 by T114. Consequently ‖T⁺−λI‖_F=o(1), so rλ²→1. Passing to any subsequential limit of b√(r−1) now gives

    U⁺/√(r−1)→1,     E q→1,     E s→1,     β=lim b√(r−1)∈[1/3,1].

The connected compact core satisfies exactly T41's assumptions, with boundary dimension r−1. T41–44 exclude any subsequence of nonspheres. A round cylinder of rank r has perimeter j_r(v), and minimality forces this to equal min_{j≤n} j_j(v). No width, full projective profile, or free-line Jacobi inequality is needed for this implication; the planar input and all regularity assumptions of T114 remain.

Combined with T115 §4 this gives a dichotomy. If no finite chamber attains I∞(1/2), then for all sufficiently large dimensions in some uniform neighborhood of half the exact rank formula holds and only the winning round cylinders minimize. This includes half itself: the supergradient squeeze of T115 §4 works unchanged at v_j=1/2 with a chosen nonpositive first variation. The assertion about a uniform neighborhood follows by contradiction with n_j≥j and |v_j−1/2|≤1/j. If instead some sequence of these pressures stays bounded away from zero, the whole dimension-free profile is uniformly attained in bounded rank, and equality with it holds for all sufficiently large ambient dimensions. The latter branch alone supplies no rank formula.

Precision: if a finite half winner exists, padding gives minimizers of the same perimeter at half in every sufficiently large dimension. Such a winner cannot have multiplier zero by the preceding argument: then every large padding would be a minimizing round cylinder, impossible since j_r(1/2)>1/√π for each fixed r while I∞(1/2)≤1/√π. Alternatively the impossibility follows directly from T115 (choose the sign with U≥0). Thus the supergradient squeeze gives the bounded-rank branch. This last observation needs no separate width argument at zero multiplier.

**Internal coordinator check:** the signed covariance obstruction gives the negative mean support in the smaller chamber, the ordinary trace cap and spectral alignment force the essential dimension and the pressure scale, and these give the stated T41–44 inputs. In particular the normal covariance tends to zero in operator norm by $E|ν−λx|²=o(1)$ in the essential frame and bounded position covariance. The pressure-vanishing hypothesis, or its stated finite-half-winner condition, is essential.
