# T110 A–B. Unit angular Jacobi frame removes the mean-support condition from the curvature bootstrap

Under the stationary, regularity, capacity, radial concentration and adjacent signed contact hypotheses stated below and in [T107–108](T107-108-WORKING-SIGNED-LATE-CONTACT-SUPPORT.md), this proves \(|A|\to1\) in \(L^2\) and \(E(|\nabla A|^2-|\nabla |A||^2)\to0\), even when the signed mean support \(U\to0\). It uses the sharp planar half-mass result of Milman to rule out the two-plane concentration alternative and does not use the general projective classification. This file concerns the curvature bootstrap only. The proposed improved projective width step is not included, and no complete exclusion of the signed contact sequence or new profile is claimed.

### A. Centering via a unit angular tensor

Use E, s, q, K, A, D, V9's capacity cutoffs and Q as in T108. Let n=d+1, t=|x|², X_T=x−uν. Assume E t=d−bU, E xxᵀ=I−E ννᵀ−b E xνᵀ and the radial concentration (24.2) in Geometry G24; these hold by the same radial and linear drift identities, also for b√d≤2 and volume tending to half. The covariance has bounded operator norm by Cauchy on each direction. The preliminary E q<∞ for each fixed d follows from ordinary stability and the regular cutoffs, as in S6/V9; alternatively cover by finitely many tests of the unit vector below after centering and use Fatou. We do **not** presume a uniform bound on E q or b/U.

Put

    Ψ=(cos θ(|x|)·xxᵀ/t, sin θ(|x|)),

where θ equals π/2 up to √d/2 and zero from √(d/2) onwards, has values in [0,π/2] and derivative O(d^{-1/2}); the matrix component is zero near the origin. This is a smooth even unit vector in the Hilbert space of matrices and one scalar, using Frobenius norm. Its angular energy e=|∇Ψ|² is bounded by a universal constant and outside the inner cutoff equals

    e=2(d−|X_T|²/t)/t.

Indeed differentiating the rank-one projector to x/|x| gives twice the squared norm of the differentiated direction. Let Ω={|t−d|≤d^{3/4}}. Then e=2+o(1) uniformly on Ω. For any scalar g with E g²≤C, including cutoffs depending on the dimension,

    sup_x |⟨E(gΨ), Ψ(x)⟩|=o(1),     |E(gΨ)|²=o(1).

For the first, the operator norm of the matrix component is O(d^{-1/2}) by Cauchy, E x_v²=O(1) and (x_v²/t)²≤x_v²/t on the support of cos θ. The scalar component is exponentially small by (24.2). For the second, integrate the first against g.

Apply ordinary even stability componentwise to Ψ−EΨ. This gives

    (1−o(1)) E(1+q) ≤ E e=2+o(1).

Also E[q ; Ωᶜ]=o(1), using ordinary stability on a scalar cutoff of |t−d| vanishing up to d^{3/4}/2 and equal to one from d^{3/4}, with o(1) mean and gradient of order d^{-1/4}. In particular E q≤1+o(1), E q |e−2|=o(1).

Let 0≤χ≤1 be even compactly supported on the regular locus and tend to one with E q |∇χ|²→0 as in V9, first for each fixed dimension. Write h=χs, gᶜ=g−Eg and Z_χ=Eχ s³. The superscript here means ordinary constant centering, not Q_c of V9. Integration of D A=(1−q)A+bA² against χ² A gives

    0≤Q((hΨ)ᶜ)≤−Eχ² K + b Z_χ + E q|∇χ|² + o(1)(1+Z_χ),
    Q((hΨ)ᶜ,Ψᶜ)=Eχs−Z_χ+o(1)(1+Z_χ).                      (110.1)

Indeed before centering the diagonal is exactly
E[χ²((e−2)q−K−b tr A³)+q|∇χ|²].
The uncentered cross term is E h(e−1−q) since Ψ·∇Ψ=0. Replacing e by 2 incurs o(1) in both by the above shell estimate. Every centering error is controlled by the preceding projection estimates against E(1+q) or E(1+q)h. The limits o(1) are uniform in χ, from d→∞; the capacity error is displayed separately. The uncut Ψ and constants can themselves be approximated by admissible cutoffs in using the bilinear form.

By Cauchy for centered Q, the square of the second expression in (110.1) is bounded by the first times Q(Ψᶜ)=O(1). It follows first that Z_χ stays bounded for all sufficiently fine cutoffs and large dimensions (otherwise divide the square estimate by Z_χ²), then by Fatou and passage to the limit

    E s³=E s+o(1),               E K=o(1).                       (110.2)

No fourth curvature moment and no division by U have entered.

### B. The angular energy cannot escape into a two-plane

We give the details so that the sign and scope of the small-support assertion are explicit. Write S=A/s at s>0, a=tr S³, z=tr S⁴, M₀=(tr A⁴)^{1/4}, N₀=(q−M₀²)^{1/2}. The signed V41 derivative bound |∇N₀|²≤C K follows from the symmetric Codazzi inequality with p=max|κ_i|/s:

    K ≥ 2(1−p²)|∇s|²/(1+2p²),

and the inequality |∇_S√z|²≤4(1−z) on the unit Hilbert sphere. Thus E(1+q)(N₀−EN₀)²=o(1) by ordinary stability. All these bounds hold for cutoffs and at zero levels as in V41; the map N₀ is Lipschitz and E s³=O(1) by (110.2). For the weighted conclusion one can first test compact cutoffs times N₀ with the mean restored by the admissible constant; the errors vanish by the capacity for q, and Fatou gives the asserted bound. In particular there is no prior assumption E q N₀²<∞.

As in V41, no fixed plane can asymptotically carry the normals, since the projection along its complement and Gaussian BV compactness would give a centrally symmetric planar half-mass set of perimeter at most 1/√π, strictly less than the planar sharp value. The argument uses the planar half theorem, not the convex-slice alternative for general dimension. In particular m=Es is bounded below: otherwise Eq≤√(Es Es³)→0, and stability on the entries of ν⊗ν gives 1−|Eν⊗ν|²≤2Eq, concentrating the normals on a line.

Suppose EN₀→0. Then E q N₀²→0. Regard S as a symmetric ambient tensor with Sν=0 and put Π=S+a ν⊗ν, multiplied by s where s=0. We have

    q |∇^{amb}Π|² ≤ 10K +2q²(z−a²) ≤ 10K+C q N₀².

Indeed the off-diagonal normal blocks are (aI−S)A, and |∇a|≤3|∇S|. The second bound follows from z−a²≤C(1−p²)≤2C(1−√z), using |a|≥p³−(1−p²)^{3/2} when that lower bound is positive. Put C₀=E(sΠ)/m. Test even stability with s(Π−C₀) componentwise. The scalar ground-state computation of V9 with bounded multiplier gives

    2E q |Π−C₀|² ≤ E q |∇Π|² + O(b E s³)=o(1).

For rigor use χs and C_χ=E(χsΠ)/E(χs), let χ→1, and control the cross gradient by Cauchy and the displayed bound. These tests are Lipschitz through s=0; alternatively use the tensor equation multiplied by χ²|Π−C_χ|² A. Since E q(1−p²)≤2E N₀²→0, Π is q-weighted L²-close to the signed rank-two projection onto the leading principal direction and ν. As E q≥m² stays positive, one such signed projection is close in Frobenius norm to C₀, by averaging. For its plane L it follows that E q|ν_{L^\perp}|²→0 and E|proj_{L^\perp} A|²→0. The even scalar |ν_{L^\perp}|² has variance o(1) by stability and the second estimate. Since q is uniformly integrable by (110.2) and Eq stays positive, the first estimate now gives E|ν_{L^\perp}|²→0, a contradiction.

Consequently EN₀ stays bounded below. Take a fixed smooth cutoff equal to one on N₀≥2δ and vanishing below δ, with 2δ below the eventual lower bound for EN₀. Multiply by a smooth large-s cutoff equal to one up to R and vanishing from 2R, and call the product h. On the active region the preceding Codazzi bound gives |∇s|²≤C_{R,δ} K, since N₀²≤s²(1−p²), and |∇N₀|²≤C K. Integrate

    D log s =1−q + b tr A³/q + K/q − |∇log s|²

against h. All derivative terms are o(1) for fixed R,δ by (110.2), including the term from ∇h; ordinary cutoffs are permitted because s≥δ there. The cubic after division by q is bounded by s. Hence E h(1−q)=o(1). Since the low N₀ exception has probability o(1) and E s³=O(1), sending R→∞ yields Eq→1. Finally

    E (s−1)²(s+1)=E s³−E q−E s+1→0.

This proves s→1 in L² without relying on η, including when U tends to zero arbitrarily quickly.

**Internal check:** the coordinator independently read the centered Hilbert-valued energy, high-dimensional angular shell, cubic curvature integrability, two-plane concentration/planar BV argument, and cutoff drift of the logarithmic curvature norm. The proof remains conditional on the stated regular-locus and cutoff input.
