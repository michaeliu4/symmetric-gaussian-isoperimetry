# S52. Conditional rigidity from a smooth or matching one-sided profile support

**Scope.** Use A2–3, S4 and S6 with probability normalization and normalized Gaussian surface expectation E. Suppose a minimizing symmetric set of mass m has P=j_k(m)>0, with R the corresponding χ_k quantile and b=R−(k−1)/R>0. Suppose that on at least one side of m the actual profile is bounded below by j_k, and that the minimizer's first-variation multiplier equals j_k′(m)=−b. In particular these assumptions hold at an interior smooth active branch if profile equality is known locally: the multiplier is then forced. At a rank switch the derivative hypothesis is **not** automatic.

For any compact even regular test f with nonzero average, choose the sign of its variation so that the mass moves into the stated side. The second-order inequality uses the same Q(f) for either sign, since first derivatives agree. For tests of zero average ordinary constrained stability suffices. Thus
    Q(f) ≥ −a(E f)²,     a=−P j_k″(m)=1+(k−1)/R²=2−b/R<2.
Via S4 including cutoffs the set has a convex representative, an origin-symmetric compact core times free directions, U=E u>0, u=x·ν. The test f=u with Lu=2u−b gives
    2Var(u) ≤ bU(1−U/R),
so U≤R. Write h=E H=U−b≥0. Centered ordinary stability yields Eq≤h/U for q=|A|². S10's weighted Jensen bound gives for s≥0
    E Σ κ_i²/(1+sκ_i) ≤ h/(U+s).
Indeed at h>0 apply Jensen to x/(1+sx) with weights κ_i dμ/h and use Eq≤h/U. At h=0 all κ_i vanish by convexity so the same inequality holds directly. The exterior tube formula and Jensen for the exponential yield
    (1−m)/P ≥ L_b(U)
        := ∫₀^∞ exp[−bt−t²/2−∫₀ᵗ s(U−b)/(U+s) ds] dt .
This is continuous and strictly decreasing in U≥b, since ∂_U[(U−b)/(U+s)]=(b+s)/(U+s)²>0, and is dominated by the Gaussian tail. Because R(R−b)=k−1, L_b(R)=(1−m)/j_k(m). Therefore U≥R and equality holds throughout. Constant support u=R forces the compact convex core to be a ball: every supporting direction occurs and its support is R. Its dimension is 1+R(R−b)=k. This includes the h=0 slab with U=R=b. Up to rotations and null sets this is the stated cylinder.

**Half-mass qualification.** Suppose the actual profile agrees with j_n on the right of 1/2. Complement a half minimizer if necessary to select λ=−b≤0. The right variation gives b≤b_n=−j_n′(1/2). If b>0 and U>0, S6 gives convexity and S10 yields
    (1/2)/j_n(1/2) ≥ L_n(b) ≥ L_n(b_n) = (1/2)/j_n(1/2).
Strict decrease of L_n forces b=b_n. The matching one-sided proof above applies. Equivalently, U≤r_b in S10 by H²≤(n−1)q and centered stability, so equality in L_b forces U=r_b with constant H and equal principal curvatures. This argument does not exclude b=0 or the opposite sign sector U≤0; an independent strict exclusion is necessary. At an ordinary downward rank corner with profile equal to the two branches on their respective sides, any minimizer having either endpoint slope is a cylinder by the one-sided proof. Strictly interior slopes remain outside this argument. No global value inequality is assumed as an established theorem in this note.


Internal verification is scoped to the stated hypotheses, not a proof of the full Gaussian profile independent of the projective input.
