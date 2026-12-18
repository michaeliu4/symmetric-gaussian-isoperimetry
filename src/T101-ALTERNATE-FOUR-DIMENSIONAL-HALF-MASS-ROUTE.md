# T101. An alternate four-dimensional half-mass route

Sections A–C independently cold-read by Reflections. The application still relies on the width as printed here, and is not needed by [S099](S099-PRESCRIBED-DIMENSION-FOUR-PROFILE-AND-EQUALITY.md). A width-free variant remains work in progress. Use [R115](R115-PROJECTIVE-THREE-SPHERE-GAUSSIAN-COMPARATOR.md) for the angular comparator, from the Ritoré–Ros three-dimensional projective theorem only.

# Barthe transport XI. An extra radial dimension at the nonconvex orientation

## T101. A Gaussian two-coordinate comparison in prescribed dimension four

**Scope.** In R⁴, let K be a centrally symmetric set of finite Gaussian perimeter P and measure 1/2. Suppose P has finite Gaussian boundary second moment and the Gaussian first variation with the outward normal is H−u=b≥.14 (in particular the dilation identity below holds), with x=∫u dPγ≥0, u=⟨position,ν⟩. Then
    P>.581.
This is a strict barrier for a wrong-sign winner; it does not say that the half-mass minimum is .581. In fact the ball costs <.57405. No unconditionality, smooth curvature bound, dimension-free attainment, numerical search, or boundary splitting is used in this comparison. Here the RP³ angular estimate (101.2) is an input; Reflections has a separate derivation from Ritoré–Ros.

### A. Why one more radial dimension

Let v(r)∈[0,1] be the spherical probability occupied by K on the sphere of radius r, and let F_n and ρ_n be the χ_n CDF and density. We have
    ∫v dF₄=1/2,     x=∫(4−r²)v dF₄,     ∫(r²/3) dPγ=P−bx/3.                   (101.1)
These identities follow from ordinary Gaussian divergence and the first variation with the dilation vector field. Equivalently, the latter has tangential trace 3 and Gaussian tangential first variation 3−r². Smooth cutoffs are harmless by the moment hypotheses.

Write Φ,φ for the standard normal CDF and density, and I(s)=exp(−Φ⁻¹(s)²/2)=√(2π)φ(Φ⁻¹(s)), extended continuously by zero. The even isoperimetric profile J on the unit three-sphere, with normalized area probability, satisfies
    J(s) ≥ .95 I(s).                                                           (101.2)
Radial slicing with weight r²/3 therefore yields
    P−bx/3 ≥ ‖( r²ρ₄ Dv/3,  .95 r ρ₄ I(v) dr/3 )‖_{TV}.                      (101.3)
Here and below the norm of a pair of measures is its vector total variation. Indeed pushing Gaussian boundary area to r after multiplying by (−ν_r,√(1−ν_r²)) gives, respectively, ρ₄ Dv by radial integration by parts and ρ₄ times the angular perimeter divided by r by the tangential coarea formula. The length of this unit vector is one. Work on annuli and pass to limits, so that v need only be locally BV; the singular part in the radial derivative is retained.

The angular density rρ₄/3 is exactly κρ₅, κ=√(π/8). Remove the very short interval r≤a=.75 and put
    C=1−F₅(a),   G(r)=(F₅(r)−F₅(a))₊/C,   R=3κC,   h=dG/dF₄=(r/R) 1_{r>a}.
The purpose of this deletion is to provide the radial margin in the next display. We claim
    .95 κ C > .588,       r²ρ₄(r)/3 ≥ .588 I(G(r))   (r>a).                    (101.4)
Consequently changing radial coordinate to z=Φ⁻¹(G(r)) and writing V(z)=v(r) gives
    P−bx/3 ≥ .588 ‖( √(2π) φ(z) DV, I(V(z)) φ(z) dz )‖_{TV}
           ≥ .588 I(∫v dG).                                                   (101.5)
The last inequality is just ordinary Gaussian isoperimetry in the plane, not an even isoperimetric conjecture: take the subgraph y≤Φ⁻¹(V(z)). Its mass is ∫Vφ and its Gaussian perimeter multiplied by √(2π) is the displayed norm for smooth V bounded away from 0,1. For local BV V, one may freeze V at continuity points tending to ±∞, with the constant tails costing o(1) in the second component and no jumps. Apply one-dimensional convolution, noting that convolution of the vector measure cannot increase its total variation and the commutator with φ tends to zero in norm on compact sets, while I(V_ε)→I(V) in local L¹ by continuity. Finally replace V_ε by δ+(1−2δ)V_ε and pass δ↓0. The change of radial variable on the open interval (a,∞) preserves the ordered derivative measure by pushforward, including jumps.

### B. A two-turn radial comparison

For r>a let L=r²ρ₄(r)/3−.588 I(G(r)) and k=4·.588/C. Then
    dL/dG=κ C [5−r²+k Φ⁻¹(G)].
Its sign is the sign of D=G−Φ((r²−5)/k). The ratio of the two positive derivative densities in D is a positive constant times
    r³ exp(−r²/2+(r²−5)²/(2k²)).
Its log derivative multiplied by r is 3−r²+2r²(r²−5)/k², a quadratic in r². Hence D′ has at most three zeros. Also D starts negative at a, tends to zero from below at infinity, and D′ is eventually positive. Thus D has at most two distinct interior zeros (Rolle between successive zeros and one more extremum past the last, with an additional critical point at any nonsign-changing zero; three simple sign changes contradict the endpoint signs). There are exactly two because
    G(1.174) < .06364 < .06376 < Φ((1.174²−5)/k),
    G(1.177) > .06441 > .06414 > Φ((1.177²−5)/k).
At the first zero L is positive: r²ρ₄/3≥1.174⁵ exp(−1.174²/2)/6>.18659, whereas G(r)≤G(1.177)<.06442<Φ(−1.518) and .588 exp(−1.518²/2)<.18579. The other possible minimum is the limit zero at infinity. This proves (101.4) since C∈(.98965575,.98965576).

### C. Returning to the original mass

For y=|∫v dG−1/2|, both total-variation estimates
    y ≤ min(.153, .038+.13x)                                                  (101.6)
follow from (101.1). Indeed ∫(h−1)₊dF₄=F₄(R)−G(R)<.153. For the second use the mean-zero density h−1−.13(r²−4), positive exactly between the roots l,L of .13r²−r/R+.48=0. They are both above a. The integral of its positive part equals
    [ G(r)−F₄(r)+.13rρ₄(r) ]_{l}^{L}<.038,
using (rρ₄)′=(4−r²)ρ₄. More explicitly R∈(1.86052,1.86053), l∈(1.30488,1.30490), L∈(2.82958,2.82961), and the bracket belongs to (−.0273,−.0271) and (.0098,.0100) at l and L respectively.

On |s−1/2|≤.153, |Φ⁻¹(s)|≤.4, so I″=−2π/I>−7 and I(s)≥1−3.5(s−1/2)². Thus
    P ≥ .14x/3 + .588[1−3.5 min(.153,.038+.13x)²] > .581.
Indeed this lower bound is concave up to x=(.153−.038)/.13, increasing thereafter, with endpoint values >.58502 and >.58110. This finishes the comparison.

All displayed decimal point checks are elementary rational enclosures. One option is 3.14159265358<π<3.14159265360; use ρ₄=r³ exp(−r²/2)/2, F₄=1−(1+r²/2)exp(−r²/2), ρ₅=√(2/π) r⁴ exp(−r²/2)/3. In evaluating Φ and F₅ integrate the alternating Taylor lower and upper sums for exp(−r²/2) term by term through degrees 41 and 40 in r²/2. All arguments here have |r|<3. No mesh or interval sweep is required.

### D. Application interface

For a centrally symmetric half-mass minimizer, the direct Gaussian width result T35–39 and the signed-distance upper sweep (or its already established archive equivalent) imply
    ρ₄(√3) ≤ P exp(b²/2),      b=|H−u|.
Indeed the normal Jacobian of either signed offset s up to the cut locus is bounded by exp(bs−s²/2) on choosing the positive-pressure orientation. This application uses the regularity/cut/sweep conclusions in the width notes, not merely a first-variation identity. Since P≤j₄(.5)<.57405, while ρ₄(√3)>.57970 and .57405 exp(.14²/2)<.579704<ρ₄(√3), we obtain b>.14 (ρ₄(√3)>.579709). T101 forces x<0 in the positive-pressure orientation. Reversing sides now gives U>0 in the negative-pressure orientation, hence convexity by S6; in particular the S10 hazard initialization in T99 holds for dimension four. Once equality I₄(τ₃₄)=j₄(τ₃₄) is available from the upper arc, T99 fills [1/2,τ₃₄] and symmetry fills the opposite side. This conclusion is conditional on the indicated width and knot inputs; the present comparison itself does not establish either input.
