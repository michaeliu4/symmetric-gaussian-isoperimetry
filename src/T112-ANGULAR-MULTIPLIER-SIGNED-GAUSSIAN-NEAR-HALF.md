## T112. An angular multiplier removes all support hypotheses in the signed comparison

**Statement (internal candidate).** Let d→∞, n=d+1, and let E be a sequence of centrally symmetric Gaussian stationary chambers, even volume-preserving stable on the regular boundary, in the regularity and cutoff class of T108–110. Write H−u=b, |b|=O(d^{-1/2}), orient E so δ=γ(E)−1/2≤0 and assume U=Eu≥0 (the boundary expectation is denoted by E in formulas). If |δ|=O(d^{-1/2}) and P=1/√π+O(1/d), then

    √π P ≥ 1−(3π/2)δ²+min{1/(4d), πδ²/2+1/(18d)}−o(1/d).        (112.1)

In particular no sequence of **nonconvex** fixed-ambient Barthe contacts is possible when k→∞, k<n, n/k bounded, τ_k≤m≤τ_{k−1}, P=j_k(m), and the multiplier in the larger-volume orientation is −b with 0<b≤b_k(m). Indeed complementing gives δ=1/2−m, H−u=b and U>0 by S6. Rank separation gives √πδ=−(1/3+o(1))/√k, b=O(1/√k), and √πP=1−1/(6k)+o(1/k), contradicting (112.1) because 1/k=O(1/d). No lower pressure bound, no assumption on b/U, and no width or projective comparison are required. We use ordinary stability, the planar half gap, and Variations’ signed quadratic comparison. The needed normal-tube upper bounds require the regular-nearest-foot property and therefore the statement is only for the indicated regularity class. This is not a finite cutoff or an unrestricted profile theorem.

### A. The defect bound without dilation

Set λ=d^{-1/2} (small scale, not a curvature multiplier), B=|X|+V+Z+λ² with X=1−Eq, V=Var s, q=s², Z=E (tr A⁴/q), as in T108. Use T110 §§A–B as written: for |b|≤Cλ the radial moment bound is unchanged, all cubic estimates use |b|, and no sign of b or U matters in that bootstrap. Thus E s³=O(1), s→1 in L², Z→0 and B→0. For the last implication one may use just the strict scalar contact in signed V43 and s→1: for each ε>0 the weighted fraction of |κ_i|/s≥ε must tend to zero, since otherwise E Y stays below 1 by a fixed amount whereas E Y≥1−O(λ²). The uniform integrability of q then gives Z→0.

Use the weighted Ky Fan M, residual N, defect measure E_R and fixed R of T108A, with the actual signed tie convention from the T108 addendum. Let c=EM, J=EM³. In particular

    EM²≤C_R√B,      c≤C_R B^{1/4},      J=O(1).

We replace (108.2) by an angular test. For the T110 unit-vector Ψ and e=|∇Ψ|² we have

    E e=2+O(λ²),     E(e−2)²=O(λ²),
    sup_x |⟨E(gΨ),Ψ(x)⟩| ≤ C λ² √(E g²).                   (112.2)

Indeed E(t−d)=−bU=O(1), E(t−d)²=O(d), and outside |t−d|≤√d log d all fixed radial polynomial costs decay faster than any inverse power by (24.2). Expand 2(d−|X_T|²/t)/t on that shell. For the last estimate E x_v⁴=O(1) for each fixed unit v, by integration of D x_v⁴=−4 x_v⁴−4b x_v³ν_v+12x_v²(1−ν_v²) and the bounded second moment. Thus the matrix component has the asserted operator norm by Cauchy and t≥d/4 on its support. The scalar component is smaller by the radial tails.

Denote ordinary centering by a superscript c on a parenthesis or vector. By (112.2),

    0≤Q(Ψᶜ)≤C B .
    0≤Q((MΨ)ᶜ)≤−∫E_R+|b|J+C_R λ√B+o(B).                  (112.3)

For the second test the uncentered diagonal is
E[(e−2)M²−bΣw_iκ_i³]−∫E_R.
All centering terms are O_R(λ² B^{1/4})=o(B), since E(1+q)M=O(1). On s≤2 use E[M⁴;s≤2]≤4R Z and (112.2) to bound E|e−2|M² by C_R λ√B. On s>2 inside the shell use e−2=o(1), E[q;s>2]=O(V)=O(B); off the shell the q integral is super-polynomially small by E s³=O(1) and Hölder. The cross term before centering is E M(e−1−q), again because Ψ·∇Ψ=0. Its centering costs O(λ²). Hence

    |E(q−1)M|≤C_R[λ B^{1/4}+B+√(λ B J)].                  (112.4)

As in V9 use χMΨ first, with capacity for q paying E M²|∇χ|², and take limits (Fatou for the defect, Cauchy for the mixed Q). Thus the left labels Q in (112.3) can be read as bounds on subsequential limits of cutoff tests; no separate q M² integrability is needed.

As in (108.4) split J at s=2: the low part is O_R(B^{3/4}), and the remaining part costs at most (4/3) times E[(q−1)M;s>2]. The negative part of (q−1)M costs O_R(B^{3/4}) by Cauchy. Since λ≤√B, (112.4) gives J≤C_R(B^{3/4}+√(λ B J)), hence J=O_R(B^{3/4}). Finally ordinary stability on the scalar M−c yields

    2 Var M + ∫E_R ≤ |b| J + 2c E(q−1)M + c² X.           (112.5)

This follows by expanding the centering against the M² drift, again first with χM. It follows that

    Var M + ∫E_R = O_R(λ√B + B^{5/4}).                       (112.6)

In particular this is o(B) if B≫λ². This is the key point: the angular multiplier replaces the signed dilation correction η(EM)², even if U vanishes.

### B. Transfer and trace sign

If B≫λ² along a subsequence, the remainder of T108B applies from (108.5) onwards verbatim with O(λ²) in place of the initial perimeter/mass error and the bounds (112.6). The cubic terms are O(λ√Z)=o(B). The two inequalities are

    0≤X/4+.45 V−Z/12+o(B),   0≥X+1.805 V−o(B).

They contradict B≫λ². Consequently B=O(λ²), Var M+∫E_R=O(λ²), c=O(√λ), E|q−1|M=O(λ^{3/2}) by (112.4) and its negative-part bound. These are exactly the data used after (109.2), with the small scale λ replacing b in all orders. T109's one-eigenvalue freeze, ambient Poincaré and the signed V8 transfer therefore yield

    tr T²=1+O(λ²),    tr T⁴=O(λ²),    T=E x⊗ν,
    √πP ≥ 1−πδ²−(√π/3)δs₃+s₄/4−7s₃²/36+o(λ²),

where s_j=tr((T/‖T‖)^j) and ‖·‖ is Frobenius. This application of V8 uses the compact-extension argument and inverse moment replacement in T109, not a positive-spectrum hypothesis on T.

If s₃≥0, use δ≤0, s₄≥1/(d+1) and s₄≥s₃²; these give s₄/4−7s₃²/36≥s₄/18≥1/(18(d+1)). For s₃<0, tr T=U≥0 gives s₁≥0; Cauchy against the all-ones vector gives

    s₄−s₃²=Σ(λ_i²−s₃ λ_i)²≥(1−s₁s₃)²/(d+1)≥1/(d+1),

where λ_i are the normalized eigenvalues. The remaining s₃²/18−(√π/3)δ s₃ is ≥−πδ²/2. Thus (112.1) holds in both cases and gives the claimed contradiction at the contact, with a strict uniform gain at least 1/(18d) above the limiting parabola at the current mass. It does not rely on any smallness of U once its sign is fixed.

**Coordinator cold check.** The check covers the exact centered angular energy and $E(q-1)M$ polarization, the scale replacement $d^{-1/2}$ (rather than the pressure) throughout the relative variance argument, the clipped tensor inputs to the earlier signed V8 transfer, and both trace signs. In the bounded-ratio contact application the residual $o(1/k)$ is $o(1/d)$ because $d/k$ is bounded. The result stays conditional on the cited normal-tube regularity and capacity inputs and the signed V8 transfer. Neither this bound nor the earlier T111 gives an effective starting dimension or a global profile theorem.

**Second independent read:** Rank also cold-passed the $|b|\le C d^{-1/2}$ normalization, cutoff/ordinary energy estimates, clipping and signed calibration, and the uniform $1/(18d)$ gap, within the same assumptions. No conclusion is drawn for unbounded ambient-to-active-rank ratio.
