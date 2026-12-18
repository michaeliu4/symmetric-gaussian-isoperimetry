# Barthe fixed dimension — Rank lane, Dec 13, 2026

All quantities below use probability perimeter; multiply by √(2π) for the lab’s surface convention. Let ρ_k be the χ_k density, F_k its CDF, R_k=F_k^{-1}, j_k=ρ_k∘R_k. Put m=max(a,1−a), δ=m−1/2 and B_n(m)=min_{1≤k≤n} j_k(m).

## External inputs and scope audit
Chen, https://hexagonmath.org/pdf/2611.00518v1 §§2–6 (preprint, not a peer-review assertion), uses Viana’s real projective classification to compute the unrestricted-dimensional infimum C(m)=inf_{k≥1} j_k(m). I checked the internal steps: spherical Jacobi tests pin NT within 1 of the block rank when both ranks exceed 1; two divergent chi-square blocks with this pinning force mass 1/2 by CLT, and Stirling gives limiting density 1/√π. A fixed smaller rank converges to the corresponding χ density or its reflection. Pointwise concavity, a common local Lipschitz bound and a symmetric BV approximation allow varying-mass lifts. The tangential gradient in the lift is √(1−⟨x,ν⟩²/N). No claim that the rank is ≤ the original ambient dimension follows from the lift. For m>1/2 the infimum is attained in finite rank, with k≤25/(18πδ²) for k≥2 by Prop. 5.3; the same bound holds trivially for k=1. At 1/2 each finite rank exceeds 1/√π. Nonattainment by *all* finite-dimensional sets is a further §7 argument invoking Heilman; not needed below. The source’s Lemma 5.1 picks the larger-volume ball orientation. Its Theorem 1.2 implies kδ²→1/(9π) along any attaining ranks as δ↓0.

## R1. Single crossing of chi quantile densities (direct proof)
For positive integer k<l there is a unique τ_{k,l} in (0,1) such that j_k>j_l below τ and j_k<j_l above it. In particular, no smaller rank goes out of favor and then returns on increasing mass. No claim that every rank occurs.

Let h(a)=R_l(a)−R_k(a)>0 by the independent χ² increment. It tends to zero at both ends: for any t>0, ρ_l(x+t)/ρ_k(x) tends to 0 as x→∞, so 1−F_l(x+t)<1−F_k(x) eventually. At a stationary point of h set x=R_k(a), t=h(a); H(y)=F_l(y+t)−F_k(y) satisfies H(x)=H′(x)=0. But H(0)>0, H(∞)=0 from above, and the log derivative of q(y)=ρ_l(y+t)/ρ_k(y) is
(l−1)/(y+t)−(k−1)/y−t.
Its sign after multiplying by y(y+t) is that of a concave quadratic, negative at infinity and nonpositive at zero. Thus q can only decrease, increase, decrease (possibly with an empty phase). A root q=1 on an initial decreasing piece makes H>0 there by H(0)>0. A root on the final decreasing piece also has H>0 by integration from infinity. This excludes the piece endpoints too; a degenerate monotone case is immediate. Consequently q′(x)>0, H″(x)>0, and by implicit differentiation of F_l(y+h(F_k(y)))=F_k(y), h″(a)<0. Every stationary point is a strict nondegenerate maximum; hence exactly one exists. Use h′=1/j_l−1/j_k to conclude.

## R2. Exact finite cutoff for the dimension-free bound
Let A=e^(1/3)/(18√π), L_n=⌈450 e^(−2/3)n⌉, and
T_n=min_{1≤k≤n} max_{n<l≤L_n} τ_{k,l}.
Then 1/2+A/√n<T_n<1 and
B_n(m)=C(m) iff m≥T_n, for 1/2≤m<1.
Consequently Barthe in dimension n holds for m≥T_n (via Chen) and the dimension-free estimate alone is strictly insufficient on the entire central interval m<T_n. This does not characterize actual equality cases outside cylinders, or say the conjecture fails anywhere. Moreover n(T_n−1/2)²→1/(9π).

Proof: let J(m)=√2 φ(Φ^{-1}(m)) with φ,Φ standard normal density and CDF. C≤J by the χ-rank limit (CLT on χ² and Stirling at its quantile). Lemma 3.2 of Chen gives j_k(1/2)>exp(1/(18k))/√π and k−2/3<R_k(1/2)²<k exp(−2/(3k)). Thus the initial negative slope s_k=−j_k′(1/2)=(R_k²−k+1)/R_k is at most e^(−1/3)/√k: for k=1 this follows immediately, and for k≥2 one has √k s_k≤(1/3+2/(9k))/√(1−2/(3k))≤(4/9)√(3/2)<e^(−1/3). While j_k≥J and m≥1/2, (j_k−J)″=2/J−(1+(k−1)/R_k²)/j_k>0. Its tangent line at 1/2 therefore precludes a first zero at δ≤A/√k. Hence B_n>C throughout δ≤A/√n. For δ≥A/√n all attaining ranks are ≤L_n by Chen’s rank bound. A rank ≤n attains the unrestricted ball minimum iff some k≤n beats or ties every l in (n,L_n], equivalently m≥T_n by R1. This test fails at δ=A/√n, so the threshold strictly exceeds that mass. Finally for any fixed b>0, at δ=b/√n each attaining k has k/n→1/(9πb²) by Theorem 1.2. Taking b on either side of 1/(3√π) squeezes the asserted limit.

R1–R2 are direct deductions, not claims of literature novelty. Remaining gap: lower bound B_n on the central interval for arbitrary finite-perimeter symmetric sets; a candidate-only comparison cannot supply it.

## R3. Strict rank order at half, with a gap
For real 1≤k<l,
log(j_k(1/2)/j_l(1/2))>(1/k−1/l)/18.
In particular every crossing in R1 is strictly above half, and the unique winning rank at half in the candidate family is n. This comparison is independent of the projective classification.

Proof. Let x=k/2, M=M(x) the Γ(x,1) median, t=log(x/M), z=xt, ψ=(log Γ)′. Berg–Pedersen, Proposition 3.6, https://archive.intlpress.com/site/pub/files/_fulltext/journals/maa/2006/0013/0001/MAA-2006-0013-0001-a004.pdf#page=7 , gives z decreasing to 1/3; Chen–Rubin M>x−1/3 implies z<−x log(1−1/(3x))≤(log 3)/2<2/3 for x≥1/2. Hence M′/M≥(1+t)/x, and x−1/2−M<0. Differentiating
g(x)=log j_{2x}(1/2)= (log 2)/2 +(x−1/2)log M−M−log Γ(x)
gives
g′=log M−ψ+(x−1/2−M)M′/M
≤log x−ψ−(1+t)/(2x)+1−(1+t)e^(−t)
< x^(−2)(1/12−z/2+z²/2) ≤ −1/(36x²).
Here 1−(1+t)e^(−t)=∫₀ᵗ u e^(−u)du<t²/2. For the digamma bound, f(x)=1/(2x)+1/(12x²)+ψ(x)−log x tends to zero, and f(x)−f(x+1) as a function of s=1/x vanishes at zero and has derivative s⁴/(6(1+s)³)>0 by ψ(x+1)−ψ(x)=1/x. Therefore f(x)>0. Integrating the bound on g′ proves the assertion.

## R4. Why the radial slicing relaxation loses necessary information
Consider symmetric star-shaped sets whose mass on each ray is q(θ)=F_n(r(θ)). For Lipschitz q bounded away from 0 and 1 the exact Gaussian perimeter is the spherical average of √(j_n(q)²+|∇q|²/R_n(q)²), and mass is the average of q. Replacing the angular levels separately by antipodal isoperimetric profiles via coarea and Jensen would give the relaxation
L_n(q)=∫₀¹ √[j_n(q(u))²+I^S_n(u)² q′(u)²/R_n(q(u))²] du
where q is now a monotone angular quantile, and I^S_n is for the UNIT sphere. Indeed on each regular level the coarea expression is a norm of (j_n/|∇q|,1/R_n) integrated on that level; triangle inequality then gives the asserted bound, changing variables to its mass parameter. This expression alone cannot yield the conjecture, even in the star-shaped class.

At q=1/2+ε h for a bounded increasing Lipschitz h of mean zero, the second derivative of L_n at zero is
[∫ I^S_n(u)² h′(u)²du − (n−1+R_n(1/2)²)∫h²du]/[j_n(1/2)R_n(1/2)²].
Take even n→∞. Chen Prop. 3.3 gives I^S_n/√n→C locally uniformly and (n−1+R_n²)/n→2. Use h equal to the normal quantile clipped to [−M,M]. Then ∫h²→1 as M→∞, whereas ∫C²h′²→∫C²/φ(Φ^{-1})²<2: the integrand is ≤2 by C≤J and is strictly smaller on a nonempty interval by Chen’s expansion C(1/2+t)=1/√π−(3√π/2)t²+O(t⁴), versus J=1/√π−√π t²+O(t⁴). Fix M sufficiently large, then n sufficiently large and even. The second variation is strictly negative. If necessary, add a small multiple of u−1/2 to h to make it strictly increasing, preserving this inequality by continuity. This violates L_n≥j_n(1/2)=B_n(1/2) locally, NOT Barthe. True spherical even Poincaré has eigenvalue 2n; the angular deficit from independent optimizations is of order n, not a harmless error. Any repair must retain compatibility across levels (or other information controlling their normal speeds).

## R5. Every sufficiently large rank occurs; high-dimensional residual is purely the ball inequality
For all sufficiently large integers n,
T_n = τ_{n,n+1} = 1/2 + (1+13/(36n)+O(n^(−2)))/(3√(πn)).
The rank n wins uniquely in the unrestricted ball family for τ_{n,n+1}<m<τ_{n−1,n}. For 1/2≤m≤T_n it uniquely wins the truncated family. Thus the only missing lower bound in high ambient dimensions is P≥j_n(m) in this one interval, with the boundary point inherited from Chen. This is an asymptotic statement, not a claim about every small rank and not an unrestricted theorem.

Derivation. Write u=k^(−1/2) treating rank as real and t=m−1/2, G(u,t)=j_k(1/2+t), Z=R_k(1/2+t)−1/u. Berg–Pedersen Prop. 4.2 (link under R3) gives M(x)=x−1/3+8/(405x)+184/(25515x²)+o(x^(−2)), M′(x)=1−8/(405x²)−368/(25515x³)+o(x^(−3)). Thus b=R_k(1/2)²−k=−2/3+(32/405)u²+O(u⁴), b′(u)=(64/405)u+O(u³). Taylor expanding
log(√π G(u,0))=−u²/6+((u^(−2)−1)/2)log(1+bu²)−b/2+O(u⁶)
yields G(u,0)=π^(−1/2)[1+u²/18+487u⁴/9720+O(u⁶)]. The u-derivative of this remainder is O(u⁵): use the b′ expansion, observing ∂_b of the displayed main part is O(u²), and the differentiated Stirling expansion. The exact other initial data are Z(u,0)=(√(1+bu²)−1)/u, G_t(u,0)=−(1+b)u/√(1+bu²). The equations
Z_t=1/G,  G_t=A(u,Z)=−2Z+u(Z²−1)/(1+uZ)
are smooth in (u,Z,G) near (0,0,1/√π). Hence for 0≤t≤2u the resulting expansion is
G=1/√π + u²/(18√π)−ut/3−√π t²
+487u⁴/(9720√π)−77u³t/405+2√π u²t²/9+2π ut³/9−π^(3/2)t⁴/6 + O(u⁶),
again with partial u-derivative remainder O(u⁵). One justification of the derivative estimate: replace the initial G by its degree-4 polynomial and Z by its degree-3 polynomial (errors O(u⁶), O(u⁵) respectively, derivatives O(u⁵), O(u⁴)). Smooth flow dependence and the vanishing sensitivity ∂G(t)/∂Z(0)=O(t) give the stated G errors on t≤2u. The polynomial-data flow is analytic and invariant under (u,t,Z)↦(−u,−t,−Z) with G unchanged, so odd total degrees vanish. Coefficients above follow from G_tt=A_Z/G, G_ttt=(A_ZZ−A_Z A)/G², and the limit equation G_tt(0,t)=−2/G(0,t).

For u=n^(−1/2), v=(n+1)^(−1/2), z=(u+v)/2, take [G(u,t)−G(v,t)]/(u−v). It equals G_u of the displayed polynomial at (z,t) plus O(u⁵), since u−v=O(u³). In particular it has opposite signs at t=0,u; the unique crossing lies there. Its equation first gives t=z/(3√π)+O(u³); substituting this into the degree-3 terms of that derivative gives
0=z/(9√π)−t/3+[487/2430−77/405+4/81+2/243] z³/√π+O(u⁵),
so t=z/(3√π)+11z³/(54√π)+O(u⁵). As z=u−u³/4+O(u⁵), this is the asserted expansion.

In particular τ_{n,n+1}−τ_{n+1,n+2} is asymptotic to 1/(6√π n^(3/2)), strictly positive eventually. Chain the adjacent comparisons (R1) for all ranks beyond a fixed index N where this monotonicity holds. At masses sufficiently near 1/2, rank N strictly beats all smaller ranks by R3 and continuity. This proves the asserted unrestricted and truncated winner statements for large n; R2 identifies the cutoff. The R5 argument uses Chen’s ODE but the extra crossing expansion and no-skipping conclusion are deductions here; no prior-art claim.

## R6. Analytic no-skipping argument for all ranks (internally reviewed)

Claim: τ_{n,n+1} strictly decreases for every n≥1. Hence all ranks occur, T_n=τ_{n,n+1} for every n, and B_n(m)=j_n(m) uniquely in 1/2≤m≤T_n. No assertion on unrestricted sets follows in the central interval. The proof for k≥4 uses a moving baseline at the mean of the χ² law (i.e., radius √k), not at the median.

Use u=k^(−1/2), z=u², t=√π(m−1/2), D(u,t)=√π j_k(m), Z(u,t)=R_k(m)−1/u. R1 holds for real ranks ≥1 by independent gamma increments and its same proof. We will exhibit a strictly increasing function θ(u) for 0<u≤1/2 with D_u(u,θ(u))=0 and D_ut(u,θ(u))<0. R1 then implies D_u(u,t)≥0 whenever t<θ(u), and ≤0 whenever t>θ(u). Indeed for small h>0 the pairwise difference D(u+h,t)−D(u,t) crosses from positive to negative precisely once. Its signs at masses on either side of θ sufficiently close are fixed by the derivative there, so passing to the h↓0 limit gives the weak signs elsewhere. Thus at t=θ(u), integrating the rank derivative shows u is a global minimum over 0<u≤1/2, strict if D_uu(u,θ(u))>0 as shown below (use one-sided variation at u=1/2). In particular all integers k≥5 beat both neighboring ranks at their θ. We then need only separate ranks 1 through 4.

### Baseline data and bounds
Write
b=√π(F_k(√k)−1/2), A=D(u,b), L=−(d log A/du)/u, β=b′(u)/A, ε=β−L.
Take 0<z≤1/4. Binet’s integral (https://dlmf.nist.gov/5.9.E10_2) gives log A equal to minus the Stirling remainder at x=1/(2z). Hence with B(r)=1/(e^r−1)−1/r+1/2,
L=4∫₀^∞ s e^(−s) B(2zs)/(2zs) ds.
By the coth fractions (https://dlmf.nist.gov/4.36.E3), B(r)/r=2∑_{p≥1}(r²+4π²p²)^(−1) decreases and lies between 1/12−r²/720 and 1/12. Consequently
.95<A≤1,   .325≤1/3−(2/15)z²≤L≤1/3,   L_z≤0.
The A bound follows by integrating d log A/du=−uL from u=0.

Let ξ be Berg–Pedersen’s inverse-branch sum (their eq. 7 and Props. 3.1–3.3, 5.8, appendix, linked under R3). Substituting s=log(x/y) in the Γ(x,1) CDF at x and subtracting the upper tail, then taking the two branches of e^(−s)+s, gives
b=A u W,  W=(1/2)∫₀^∞ e^(−s) ξ(1+2zs) ds=1/3+z h₀,
h_i=∫₀^∞ s^i e^(−s) ξ′(1+2zs) ds.
Here ξ(1)=2/3, c=ξ′(1)=8/135, ξ″(1)/c=−2/21. The upper bound ξ′(1+r)≤c for r≥0 is their concavity result. For a lower bound, Prop. 5.8’s positive integral gives
ξ′(1+r)/c=E[e^r/(1+V(e^r−1))²],
where V=e/(e+w) and w>0 has probability proportional to ew h′(w)/(e+w)² dw with h their mixing function. In particular 1−2EV=−2/21 by differentiation at zero. Jensen in V yields a lower bound [cosh(r/2)+(2/21)sinh(r/2)]^(−2) ≥ exp(−(2/21)r−r²/4); use log cosh v≤v²/2 and tanh v≤v. Jensen in the normalized gamma integral for each i now gives
i! c ≥ h_i ≥ i! c exp[−(4/21)(i+1)z−(i+1)(i+2)z²].
In particular h₀>.84c, h₁>.62c, h₂>.8c. Differentiation/integration by parts gives W_z=h₁, z(h₁)_z=h₂−2h₁, so
β=(1−zL)W+2z h₁,
β_z=2h₂−(1+zL)h₁−(L+zL_z)W.
The following rounded inequalities all have slack:
1/3<β≤1/3+.0695z,   0<ε<.103z,   β_z≥−.086.
Indeed β−1/3 divided by z lies between c(.84·11/12+1.24)−1/9 and 3c−.325/3; ε/z≤.0695+(2/15)z. For β_z use 1.6c−(13/12)c−(1/3+c/4)/3>−.086.

### ODE argument
The exact evolution is Z_t=1/D, D_t=Q(u,Z)=−2Z+u(Z²−1)/(1+uZ). At the baseline Z=0, D=A, D_t=−u. Partial derivatives at fixed t, evaluated there by chain rule along b, are
Z_u=−β, D_u=A u ε, D_ut=−Ω, Ω=1−(2−z)β>1/3,
Z_uu=−2u β_z+u ε β,
D_uu=A[(1−zL)ε+2z(β_z−L_z)+Ωβ]>.95(1/9−.043)>.064.
On b≤t≤b+.31u³, D>.92 and 0≤Z≤.34u³. Indeed, until a first contact D=.92 one has Z≤(.31/.92)u³ and D_t≥−u−2Z; integrating and using A>.95, u≤.5 precludes such contact.

Continue until the first zero of D_u, or the right endpoint if earlier, simultaneously requiring D_ut<−1/3 and D_uu>0 up to a possible first failure. Thus 0≤D_u≤.103u³ and
β≤−Z_u≤β+.31·.103 u⁶/.92² <1/3+.072z<.352,
Z_uu≤−2uβ_z+uεβ +.31·2·.103² u⁹/.92³ <.183u,
by differentiating Z_t=1/D twice. Using Q_u=−(1−Z²)/(1+uZ)², Q_Z=−1−(1−z)/(1+uZ)²,
D_ut≤−1+Z²+2uZ+(2−z)(1/3+.072z)<−1/3,
because Z²+2uZ≤(.34²/16+.68/4)z. Further,
D_uut=Q_uu+2Q_uZ Z_u+Q_ZZ Z_u²+Q_Z Z_uu ≥−4(Z+u)·.352−2·.183u>−1.9u.
Here Q_uu=2Z(1−Z²)/(1+uZ)³≥0, Q_uZ=2(Z+u)/(1+uZ)³, Q_ZZ=2u(1−z)/(1+uZ)³≥0. Hence D_uu>.064−1.9·.31u⁴>0. Both maintained inequalities are strict, so the only possible stopping point before the right endpoint is the first zero. D_u starts positive but below .103u³, so it must have that zero strictly before b+.31u³. The implicit function theorem and strict negativity of D_ut up to and including the zero give a smooth first root θ, with θ′=−D_uu/D_ut>0. This proves the required continuous-rank property.

### Elementary endpoint separations (rational inequalities only)
At k=4, 1/2+θ(1/2)/√π < 1−3e^(−2)+.31/(8√π)<.616. The following elementary endpoint brackets complete the proof. In each row the χ quantile lies between r and r+.00002; the displayed density bounds contain the whole range between those radii (decreasing above √(k−1)).
m     k    r         bounds for j_k(m)
.670  1   .97410     (.49645,.49649)
.670  2  1.48906     (.49137,.49141)
.670  3  1.85192     (.49253,.49257)
.630  2  1.41013     (.52174,.52177)
.630  3  1.77303     (.52086,.52090)
.630  4  2.06772     (.52122,.52126)
.616  3  1.74638     (.52959,.52962)
.616  4  2.04108     (.52954,.52957)

For a direct arithmetic check, let c_k=√(2/π),1,√(2/π),1/2 respectively, with .79788455<√(2/π)<.79788457. Lower and upper bounds for F_k(r) are c_k r^k Σ_{i=0}^d (−r²/2)^i/(i!(k+2i)) for d=17,18 respectively, and those for ρ_k are c_k r^(k−1) times the same two sums without the divisor k+2i. The signs are the integral Taylor remainder signs on the entire positive axis; in the table F_k(r)<m−.000002 and F_k(r+.00002)>m+.000002. The rational bounds on √(2/π) follow e.g. by Machin’s formula and alternating arctangent sums. No search or unbounded verification is required.

Thus τ_{1,2}>.670>τ_{2,3}>.630>τ_{3,4}>.616>1/2+θ(1/2)/√π>τ_{4,5}. The higher adjacent comparisons follow from the continuous-rank proof above. Chaining yields the claim, including the equality with T_n via R2.
**Internal review status, R1–R6.** The rank phase diagram is a direct analytic comparison within the cylinder family. The Variations lane checked the R6 ODE, constants and exact rational Taylor brackets; the coordinator checked the source dependencies (including the ξ mixture and derivatives), baseline differentiation and sign chaining. This is internal review, not external acceptance or a novelty claim. The conclusion for arbitrary sets outside the central interval invokes Chen’s dimension-free theorem; no new lower bound on arbitrary sets within the central interval follows from the rank diagram.
