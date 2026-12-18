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

## R7. Finite-size angular profile correction, uniform towards half
For antipodal angular perimeter on the unit sphere S^{n−1} divided by √n, denote the sharp probability profile by J_n. Using Viana’s classification (as encoded in Chen Prop. 2.1, with no even-n restriction on the classification), as n→∞ and t→0 jointly,
J_n(1/2+t)=π^(−1/2) [1−1/(2n)−(3π/2)t²+o(n^(−1)+t²)].
Here is a proof including rank escape. Put c=π^(−1/2). For a split k+l=n write p=k/n, q=l/n, e=(npq)^(−1/2), α=(q−p)e, so e²=α²+4/n. Under the uniform spherical law T has Beta(k/2,l/2) distribution. Let Z=ne(T−p), with quantile y at 1/2+t. Suppose k,l→∞ (no ratio restriction); then e→0. Direct beta expansion gives
P(Z≤0)=1/2+c α/3+O(e²),   f_Z(y)=(c/2)[1+O(e²+e|y|+y²)] near 0.
Indeed f_Z(0)=(c/2)[1+O(e²)] by Stirling. The density ratio at v to that at zero is
(1+qe v)^(k/2−1)(1−pe v)^(l/2−1).
For |v|≤e^(−1/8) (power of the small parameter e), its log is
−v²/4+α(v³/6−v)+O(e²(v²+v⁴)).
This follows by expanding log(1+s) through degree three; e.g., (k q⁴+l p⁴)e⁴=O(e²). Integrating the density gives the claimed half correction since ∫_{−∞}^0 exp(−v²/4)(v³/6−v)dv=2/3. On this range the error in the density after linearizing the exponential is bounded by a constant times e²(1+|v|⁶)exp(−v²/4). The discarded tails are smaller than any power of e by log concavity and the chord from 0 to each cutoff. Thus y=2√π t−2α/3+O(e²+t²).

The perimeter of that split at y, say J_{n,k}, is given by the beta coarea formula of Chen (2.1). Relative to its value at y=0 the powers in the preceding ratio are now (k−1)/2 and (l−1)/2. Stirling gives log(J_{n,k}(y=0)/c)=−(1/k+1/l−1/n)/6+O(e⁶)=−1/(2n)−α²/6+O(e⁶). Thus
log(J_{n,k}/c)=−1/(2n)−α²/6−αy/2−y²/4+o(e²+t²)
=−1/(2n)−(3π/2)t²+(α−3√π t)²/18+o(e²+t²).
For the upper bound, select the real k∈(0,n) with α=3√π t and round to the nearest integer: both ranks diverge and |dα/dk|=e³/2, so the square is negligible (e at the chosen split is O(n^(−1/2)+|t|)). A minimizing split cannot have bounded smaller rank, since the fixed-rank limit at half is strictly above c (R3 or Chen Lemma 3.2). Comparing its expansion to this upper bound forces α=O(n^(−1/2)+|t|) and proves the joint formula. In particular there is an absolute C such that J_n(1/2+t)≥c−C(t²+1/n) for all sufficiently large n and all admissible t, by nonnegativity away from the center. Concavity and symmetry give J_n≤J_n(1/2)=c+o(1).

## R8. Arbitrary symmetric cones and a quantitative near-conical obstruction
Let u_n(r)=σ_{n−1}({θ:rθ∈E_n}) be the angular fraction. Assume symmetric E_n have mass m_n≥1/2, t_n=m_n−1/2=O(n^(−1/2)), and write V_n=Var_{χ_n}(u_n). If nV_n stays bounded then, in the sequential lower-bound sense,
P(E_n) ≥ c[1+1/(4n)−(3π/2)t_n²−(π/2)V_n]+o(1/n).
In particular a sequence of strict counterexamples in the central interval 1/2≤m_n≤T_n would require
liminf [ (π/2)nV_n − 1/4 + (1−3√(πn)t_n)²/18 ] ≥ 0,
hence liminf n V_n≥7/(18π). Exact cones have V_n=0. Their sharp infimum in this regime equals c[1+1/(4n)−(3π/2)t_n²]+o(1/n), since a cone over a Viana minimizer also attains the angular bound. This is a restricted result, not rigidity of all sets.

Proof. Suppress the n subscripts; let ρ be χ_n density, E denote integration against ρ dr, w=√n/r, g=u−m, V=E g². By radial BV slicing and angular isoperimetry (see Transport T1),
P≥∫ρ √(A²+|u′|²)dr+∫ρ d|D^s u|,   A=w J_n(u).
This follows by pushing the radial signed component and angular total variation of the boundary derivative onto the radius and contracting the vector norm, then applying Viana on each slice. Localize away from 0 and infinity, then exhaust. The chi moments give Ew=1+3/(4n)+O(n^(−2)) by Stirling; E w²=n/(n−2), hence E(w−1)²=O(1/n).

It suffices to work on subsequences P≤c+O(1/n); otherwise the claimed lower bound already holds. The coarse global bound in R7 implies EA≥c−O(1/n): E w(u−1/2)²≤E(u−1/2)²+‖w−1‖₂‖(u−1/2)²‖₂=O(1/n), since u is bounded. Hence
∫ρ(√(A²+|u′|²)−A)dr+∫ρ d|D^s u|=O(1/n).
For every fixed η>0, the set S={|g|>η} has probability O_η(1/n), and E[1_S A]=O_η(1/n) by the w variance bound. Cauchy–Schwarz applied to |u′|=√[(√(A²+|u′|²)−A)(√(A²+|u′|²)+A)] on S and the BV chain rule show h=(|g|−η)_+ has ∫ρ d|Dh|=O_η(1/n). Each positive superlevel of h has measure O_η(1/n). Coarea and ordinary Gaussian isoperimetry applied to their radial lifts imply ∫ρ d|Dh|≥M_n E h, where M_n→∞ by φ(Φ^{-1}(a))/a→∞ as a↓0. Equivalently use 1D log-concave isoperimetry for the radial law. Thus E h=o_η(1/n), implying E[g² 1_{|g|>2η}]=o_η(1/n), and E g⁴=o(1/n) on letting η↓0. There is no hidden uniform-tail hypothesis.

Consequently E[(w−1)(u−1/2)²]=o(1/n), and using R7 on |u−1/2|≤η, bounding the remaining weighted tail by Cauchy–Schwarz, then sending η↓0 gives
EA=c[1+1/(4n)−(3π/2)(t_n²+V)]+o(1/n).
To recover radial gradient cost define the flux
f(r)=−(2/c)∫₀ʳ g(s)ρ(s)ds /ρ(r).
Then ‖f‖_∞=o(1). On each fixed-width interval about √(n−1), this follows from E|g|→0 and the chi density’s positive lower bound there by Stirling. Outside that interval use the closer tail (Eg=0), |g|≤1, and (log ρ)″≤−1, which bound the ratio by the reciprocal of the distance to the mode. Further E f²≤(2/c²)V: integrating by parts against any bounded smooth test H gives E f H′=(2/c)E gH, and Var H≤(1/2)E H′² by the even Gaussian spectral gap on H(|x|). Smooth compactly supported derivatives H′ in (0,∞) are dense in L²(ρ); H can be chosen constant near both ends. Also ∫ρ f dDu=(2/c)V by BV integration by parts since u is bounded and fρ vanishes at both ends.
Use the dual unit field (√(1−f²), f) in the slice bound to obtain
P≥EA−(1/2+o(1))E[A f²]+(2/c)V ≥ EA+V/c+o(1/n),
since J_n≤c+o(1), E w f²≤E f²+‖w−1‖₂‖f‖_∞‖f‖₂=E f²+o(1/n). This proves the estimate.

Finally j_n(m_n)=c[1−(3π/2)t_n²+(1−3√(πn)t_n)²/(18n)]+o(1/n) by R5. On any subsequence violating the claimed necessary condition nV_n would be bounded, so comparison proves that condition without any prior variance assumption. R5 gives 0≤3√(πn)t_n≤1+o(1) on the central interval, completing the argument.

## R9. Dilation-mode refinement of R8: no arbitrary radial oscillation
Assume t_n=O(1/√n), angular variance V_n→0 (not necessarily O(1/n)). Define
Y=(r²−n)/√(2n), d=E[(u−m)Y], W=V−d², H=V+1/n.
Then
P ≥ c[1+1/(4n)−(3π/2)t_n²−(π/2)d²+(π/2)W]+o(H).
For sequences of central violations with V_n→0 this implies
(π/2)(d²−W) ≥ [1/4−(1−3√(πn)t_n)²/18]/n +o(H).
In particular liminf n d²≥7/(18π): on any subsequence with n d² bounded the inequality first forces nW bounded and thus makes n o(H) negligible. Also, if nV→∞ then liminf d²/V≥1/2. When the Gaussian divergence identity ∫_{∂*E}x·ν dγ_∂=∫_E(n−|x|²)dγ holds (e.g. finite first weighted boundary moment), |d|=P |E_∂(x·ν)|/√(2n) where E_∂ is normalized by P. Hence liminf |E_∂(x·ν)|≥√7/3 for such violating sequences since P≤c+o(1).

Proof: Repeat R8 replacing O(1/n), o(1/n) in the estimates by O(H), o(H). The tail level is O_η(H)→0, and Cauchy–Schwarz with ‖w−1‖₂=O(1/√n) still yields all cross errors o(H). It suffices to consider P≤c+O(H). Improve the flux as follows. For a mean-zero forcing a put F_a=−ρ^{-1}∫₀ʳ a ρ. The map on L² is bounded by 1/√2 from the even Poincaré estimate under R8, and
E F_a² ≤ a₁²/2 + (E a²−a₁²)/4,   a₁=E[aY].
Indeed against a radial smooth test B, E F_a B′=E aB. First project B onto constants and Y; on the orthogonal complement the radial Gaussian Dirichlet energy is at least four times variance by the Hermite expansion (odd modes vanish and the only radial quadratic direction is Y). Orthogonality of energy follows from the exact eigenfunction relation for Y. Cauchy–Schwarz gives the stated operator bound as before.

Take a=4g−2dY, yielding E F_a²≤2d²+4W. To use a bounded dual test, replace Y by its clipping to [−H^(−1/4),H^(−1/4)] minus the mean of that clipping. This changes a by o(√H) in L² since the fourth moments of Y are uniformly bounded. Call the new forcing ā. It is bounded uniformly in n and tends to zero in L², hence ‖F_ā‖∞=o(1) by the two-tail argument of R8. With f=F_ā/c, the radial gain from flux minus quadratic penalty is at least
(1/c)E āg − (1/(2c)) E F_ā² +o(H) ≥ (d²+2W)/c+o(H).
Substitution proves the displayed refinement; no stability or shape assumption is made beyond vanishing radial variance.

## R10. Global parabola below the ball profile (for use by Transport)
For every finite integer k≥1 and 0≤s≤1/2,
√π j_k(1/2+s) > 1−3πs²/2,
where the endpoint density is interpreted as 0. Thus Chen’s dimension-free bound gives the weak parabola for all symmetric sets. The coefficient is asymptotically tight by Chen Theorem 1.2.

Proof. Define D(s)=j_k(1/2+s)−(1−3πs²/2)/√π, z=1/k, R=R_k(1/2+s), b=R²−k, λ=(1+b)/R. We have D′=3√π s−λ, D″=3√π−(1+(k−1)/R²)/j_k. Both endpoints have D>0. At any interior stationary point it suffices to show √π j_k>1−λ²/6. By median bounds b>−1. For −1<b≤0 and positive denominator, log(√πρ_k(√(k+b))/(1−λ²/6)) decreases: the sign of its derivative is the sign of −1+(b²−1)/(2(k+b)). It is positive in value at 0 because √πρ_k(√k)>exp(−z/6)>1−z/6.

Take k≥2 and 0≤b≤z/19. Integrating ∂_b log ρ_k=−(1+b)/(2(k+b)) gives log(√π j_k)≥−z/6−zb/2−zb²/4. Since (1+b)²/(1+bz)≥1+(2−z)b, one has −log(1−λ²/6)≥z/6+zb(2−z)/6+z²/72. The sum is positive because [(1.5/6)+.5/(4·19)]/19<1/72.
At b=0, √k D′≥−.024 z: in R6 notation for k≥4, 3AW≥exp(−z/6)(1+.84·(8/45)z)≥1−.024z, and for k=2,3 use F₂(√2)>.6321, F₃(√3)>.6083 (R6 integral Taylor bounds). On 0≤b≤z/19,
√k dD′/db=[3√π j_k−1−(k−1)/R²]/[2√(1+bz)]>.49,
by the preceding density bound √π j_k≥1−.2z and 1+(k−1)/R²≤2−z. Hence D′>0 at b=z/19. On b≥0 the quotient (1+(k−1)/R²)/j_k strictly increases, since (1+b)(R²+k−1)>2(k−1). Thus D″ decreases and no further minimum is possible.
For k=1 use instead 0≤b≤.05: log(√π j₁)=(log 2)/2−(1+b)/2>log(5/6), D′ at b=0 exceeds −.03 by F₁(1)>.6826, and dD′/db>.6 there. The same no-further-minimum argument concludes.

## R11. Contact curvature concentration and affine normals via the Gauss commutator

Scope. Consider smooth compact convex stationary hypersurfaces Σ⊂R^n, centrally symmetric, H−h=−b<0, outward h=x·ν, A=∇_Σν, H=tr A, satisfying the smooth-contact inequality
E[(1+q)f²−|∇f|²] ≤ a(E f)² for every smooth even f,   q=|A|²,
with 0<a≤2 and c₀≤b√n≤c₁<2 for fixed c₀,c₁>0. E denotes integration against the normalized Gaussian surface law. No assertion that the whole problem reduces to this case: the cusp and arbitrary nonstationary sets remain outside. In a full-rank interior smooth contact in the central interval, R5 and the χ quantile expansion give b√n∈[1/3+o(1),1+o(1)]. For n→∞ write T=E x⊗ν, S=E ν⊗ν, and view A as a symmetric ambient matrix with Aν=0. Then
1−E q + Var(√q) + E[|∇A|²−|∇√q|²] = O(1/n),
E ‖A−T‖_F² + E |ν−Tx|² = O(1/n),  tr(T⁴)=O(1/n),  tr(T²)=1+O(1/n),  ‖S−T²‖_* = O(1/n).
Here ∇A is intrinsic; ‖·‖_* denotes trace norm. Constants depend on c₀,c₁. This approximation alone does not prove exact roundness.

**Preliminaries.** Let D=Δ_Σ−xᵀ·∇_Σ, L=D+1+q, U=E h. We use the usual stationary identities
Dν=−qν, Dx=−x+bν, Dh=(1−q)h−b, D A=(1−q)A−bA²
(the last intrinsic), and div_μ A=0 by Codazzi since ∇H=A xᵀ. In particular E(q h)=U−b. Integration of ∇ν gives E A=T−b S. The matrix T is symmetric; E A is PSD, and S positive definite by compactness (normals realize every unit vector). For a unit vector v, L(x_v ν)=2A v+bν_vν. Applying contact to its scalar components and summing yields b vᵀT v≤a|Tv|², giving T≥(b/a)I. Hence U≥c₀√n/2. Also E q≤a−1≤1 by the constant test; since Lh=2h−b, 2Var h≤bU. The identity D|x|²=2(n−1−|x|²+b h) gives E|x|²=n−1+bU, so U≤√n+O(1/√n), Var h=O(1).

For any fixed δ>0, the contribution of |x|>(1+δ)√n to any fixed polynomial moment of |x| is exponentially small. Indeed integrating D|x|^{2p}, bounding |xᵀ|≤|x| and b h≤η|x|²+b²/(4η), gives
(1−η)E|x|^{2p} ≤ (n+2p−3+b²/(4η)) E|x|^{2p−2}.
Choose η then ε>0 small so for p≤⌊ε n⌋ the moment ratio is at most (1+δ/2)² n. Markov’s estimate at that exponent proves the claim.

**Curvature and Kato bound.** Put s=√q, K=E[|∇A|²−|∇s|²]≥0 and V=Var s. The test s (Lipschitz approximation suffices) combined with the integrated tensor equation gives
2V+K ≤ b E tr A³.                                               (11.1)
Choose δ,δ′>0 and M>4 fixed so that (1+δ)c₁≤(2−δ′)(1−1/M)². Since 0≤s≤H≤h≤|x| and E s≤1, on {s>M, |x|≤(1+δ)√n} one has b tr A³≤b s³≤(2−δ′)(s−Es)². The omitted |x| tail is exponentially small. Consequently
δ′V+K ≤ b E[1_{s≤M} tr A³]+O(exp(−c n)).                      (11.2)
In particular V+K=O(n^(−1/2)). Since U−b=E(q h),
U[1−(Es)²]=b+2(Es)Cov(s,h)+E[(s−Es)² h].
This gives 1−(Es)²=O(n^(−1/2)) by the tail estimate and Var h=O(1).

**Bulk curvature commutator.** Choose an even scalar cutoff χ∈[0,1] equal to one on {1/2≤s≤M, h≥c₀√n/3}, supported in {1/4≤s≤2M, h≥c₀√n/4}, using fixed smooth functions of s,h/√n. Its derivative is bounded by C|∇A|, since ∇h=∇H. On its support the largest principal curvature κ₁ obeys q−κ₁²≥(H−κ₁)²/(n−2)≥c>0 for all sufficiently large n. Full symmetry of ∇A implies
|∇s|²≤(1/3+2κ₁²/(3q))|∇A|²:
for a unit tangent v, pair ∇A with the symmetrization of v⊗A, whose squared norm is (q+2|A v|²)/3. Thus the integral of |∇A|² on the cutoff support is ≤C K.

In an orthonormal tangent frame contract
(∇_i∇_j−∇_j∇_i)A_{kl} with A_{ik}(A²)_{jl}
summing all indices. By the Gauss equation in a principal frame the result, up to a global sign, is
G=q tr A⁴−(tr A³)²=∑_{i<j}κ_i²κ_j²(κ_i−κ_j)².
Multiply by χ² and integrate by parts once in each summand. All terms are bounded in absolute value in total by C K. Indeed derivatives on χ or uncontracted factors cost C|∇A|, with the remaining tensor products bounded in Frobenius norm; contracted weighted derivatives are div_μ A=0 and div_μ(A²)=∇q/2 (expand the product and use Codazzi). Thus neither a dimension factor nor a large drift remains. This gives E[χ² G]≤C K. On this same support put θ=tr A³/q. Since
(q−θH)² ≤(n−1)∑ κ_i²(κ_i−θ)²=(n−1)G/q,
and H²≥c n, we have θ²≤C(1/n+G), so tr A⁴=G/q+q θ²≤C(1/n+G). Therefore
E[χ² tr A⁴]≤C(1/n+K).                                         (11.3)

**Bootstrap.** For s≤M off the core where χ=1, the exceptional probability is bounded by P(s<1/2)+P(h<c₀√n/3)≤C(V+1/n) by the preceding mean and variance estimates. On the core use (tr A³)²≤q tr A⁴ and (11.3). Then
δ′V+K≤C n^(−1/2)[√(K+1/n)+V+1/n]+O(exp(−c n)).
Absorption proves V+K=O(1/n). Returning to U[1−(Es)²] above gives 1−(Es)²=O(1/n), so 1−E q=O(1/n). Also E[(1−χ²)(1+q)]=O(1/n) by the exceptional-probability bound and q≤2(s−Es)²+2(Es)².

**Ambient alignment.** Write B=χ A as an ambient matrix. Its entries are even. Its ambient derivative energy is
E|∇^{amb} B|²=E|∇(χ A)|²+2E[χ² tr A⁴]=O(1/n);
the normal components arise in the two covariant indices of A. Summing contact over the entries gives
2‖EB‖_F²≥E[(1+q)χ²q]−O(1/n)≥E[χ²(3q−1)]−O(1/n)≥2−O(1/n).
Thus Var_F B=O(1/n), and E‖A−B‖_F²=O(1/n), so Var_F A=O(1/n). Since E A=T−b S with ‖S‖_F≤1, E‖A−T‖_F²=O(1/n). Jensen in Schatten 4-norm gives tr((EB)⁴)≤E χ⁴ tr A⁴=O(1/n), and T−EB has Frobenius norm O(n^(−1/2)), proving tr T⁴=O(1/n). Moreover tr T²≥‖E A‖_F²≥1−O(1/n) by PSD ordering. Now E x⊗x=I−S+b T, whence
0≤ E |ν−Tx|²=1−tr T²−tr(T²S)+b tr T³.
Since tr T³≤√(tr T² tr T⁴)=O(n^(−1/2)), this yields tr T²=1+O(1/n), tr(T²S)=O(1/n) and the claimed normal error. Finally
E(ν−Tx)⊗(ν−Tx)=S−T²−TST+bT³
is PSD with trace O(1/n), and TST,bT³ are PSD with traces O(1/n). This gives the trace norm statement.

## R12. Collapse of the limiting contact spectrum

Under the R11 hypotheses, the empirical spectral law of √n T converges to the point mass at 1, and ‖T−I/√n‖_F→0. Thus E|ν−x/√n|²→0. The latter follows by R11 and E x⊗x=I−S+bT, whose operator norm is bounded. This is asymptotic, not exact rigidity. All estimates below are uniform in deterministic symmetric C with ‖C‖op≤1 and T:C=0 (the colon is the matrix inner product).

**Weighted tail.** Write K₀=|∇A|²−|∇s|² and recall E K₀=O(1/n). Directly,
E|∇log h|²=1−E q−b E(1/h)=O(1/n).
Take fixed 0<ε<c₀/4 small, M>4, both independent of n. Choose smooth cutoffs ξ(h) increasing from 0 to 1 between ε²√n and ε√n, ψ(s) increasing from 0 to 1 between M and M², with |hξ′|≤2/|log ε| and |sψ′|≤2/log M. On {h≥ε²√n, 0<s≤M²}, the R11 Kato estimate yields
|∇log s|² ≤ C ε^(−4) K₀
for all sufficiently large n depending on ε,M, since q−κ₁²≥(H−κ₁)²/(n−2)≥c ε⁴ there. In particular E|∇(ξψ)|², and likewise E|∇(ξ(1−ψ))|², are ≤C n^(−1)[|log ε|^(−2)+ε^(−4)/(log M)²]. On s>0,
D log s = 1−q−b tr(A³)/q+K₀/q−|∇log s|².
Test with ζ²=(ξψ)². By completing the square against the gradient term and using convexity,
E ζ²(q−1) ≤ E ζ² K₀/q + E|∇ζ|².
Thus n E[q 1_{h≥ε√n, s≥M²}] ≤ C[M^(−2)+|log ε|^(−2)+ε^(−4)/(log M)²]. On h≤ε√n the probability and E[q 1_{h≤ε√n}] are O(1/n), with constants uniform for small ε by R11 and Var h=O(1). Since h≤|x| has the R11 exponential upper tail, we conclude
lim_{ε↓0} limsup_{M→∞} limsup_{n→∞} √n E[(1+q)h 1_{B^c}]=0,      B={h≥ε√n, s≤M²}.                  (12.1)
In the high-s part use h≤2√n outside the negligible upper tail; in the low-h part use h≤ε√n. The factor h in (12.1) matters.

**Centered trace.** Put φ=A:C and F=ν·Cν. Then |φ|≤H≤h by positivity, Eφ=−b E F, and Eφ²=O(1) by R11 and ‖C‖_F≤√n. As an ambient tensor contraction the equation is
Dφ=(1−q)φ−b A²:C−2 A³:C+2 tr(A³) F−2 C(ν,∇q).                 (12.2)
To see this, for any fixed v the tangent projection vᵀ satisfies ∇_i vᵀ=−ν_v A e_i, D^{tan} vᵀ=−A²vᵀ by div_μ A=0. Apply the product rule to A(vᵀ,wᵀ). The two cross derivatives contract Codazzi to (1/2)∇q each, giving the last term. No derivative of the ambient matrix C occurs.

Use χ=ξ(1−ψ), equal to one on {h≥ε√n,s≤M}. The contact inequality with χφ, integrated by parts using (12.2), gives
2 E χ² φ² ≤ a(E χφ)² + E φ²|∇χ|²
 + E χ²|φ| [ b q + 4 tr(A³)+2|∇q| ].
For fixed ε,M, Eχφ=o(1) by Eφ²=O(1), Eφ=O(n^(−1/2)) and vanishing probability off the core. The last expectation is o(1) by Cauchy–Schwarz: on the support s≤M² the integrals of |∇A|² and tr A⁴ are O_{ε,M}(1/n), by R11’s Kato and commutator proofs with slightly enlarged support. Hence the same holds for |∇q|² and (tr A³)² there. The cutoff cost is ≤C[|log ε|^(−2)+ε^(−4)/(log M)²]+o(1). Indeed |φ|≤h≤2√n suffices on typical radii; for large radii the ξ′ term uses |φ|≤h directly and the ψ′ term uses instead |φ|≤√n s≤√n M². To avoid a constant depending on M in this last bound, use q−κ₁²≥(H−κ₁)²/(n−2)≥c h²/n throughout the ψ′ support when ξ>0 and n is large. It yields h²|∇log s|²≤C n K₀ there, so the ψ′ cost is ≤C/(log M)² without a radius restriction.
It follows that
lim_{ε↓0} limsup_{M→∞} limsup_{n→∞} E[φ² 1_{h≥ε√n,s≤M}]=0.
For each FIXED ε₀,M₀ this implies limsup_n E[φ² 1_{h≥ε₀√n,s≤M₀}]=0 by inclusion in successively larger cores. On such a fixed core E[(1−q)² 1_{core}]=O_{M₀}(1/n) by R11. Cauchy–Schwarz there and (12.1) outside now show
√n E[(1−q)(A:C)]→0.                                           (12.3)

**Integrated identity and limit.** Integration of (12.2) uses
E C(ν,∇q)=−E q[φ−x·Cν+b F],     E q x⊗ν=E A,     E q ν⊗ν=E A².
The last two follow by self-adjointness on x,ν and integration of D(ν⊗ν). Consequently
E[(1−q)A+2 A³−b A²] = 2 E[tr(A³)ν⊗ν].                      (12.4)
To check signs, the trace is exactly E[(1−q)H]=b E q.

In (12.4), E A²=T²+o(1) in trace norm by R11. Also E ‖A³−T³‖_* =o(n^(−1/2)): on fixed bulk use telescoping and Schatten Hölder to bound by the expectation of
‖A−T‖_F [‖A‖₄²+‖A‖₄‖T‖₄+‖T‖₄²],
where ‖·‖₄ is the Schatten 4-norm. This is O_{ε,M}(1/n) by R11 and the fixed-bulk fourth moment bound. Outside use tr A³≤h q and (12.1), together with tr T³=O(n^(−1/2)). In particular replace E[tr(A³)ν⊗ν] by tr(T³) S, then use R11 to replace S by T². Contracting (12.4) against C and using (12.3) yields
√n [2T³−(2 tr T³+b)T²]:C → 0.                               (12.5)

Let ℓ=√n times an eigenvalue of T under the empirical law. Pass to a subsequential limit μ and b√n→β∈[c₀,c₁]. Moments μ_i for i≤3 converge by the fourth moment bound; μ₂=1 and supp μ⊂[β/2,∞) by T≥(b/a)I. For bounded continuous f, subtract from f(√n T) its scalar multiple of the identity enforcing T:C=0; the resulting C is uniformly bounded in operator norm, so rescale and use (12.5). It says 2ℓ³−(2μ₃+β)ℓ² is μ-a.s. proportional to ℓ, the factor being −β/μ₁ by averaging. Therefore
2ℓ²−(2μ₃+β)ℓ+β/μ₁=0  μ-a.s.
Two positive support points x<y would give xy=β/(2μ₁), whereas y μ₁>μ₂=1 forces x<β/2, impossible. The only remaining law is δ₁. This holds on every subsequence, proving the claim.

## R13. The half-mass wrong orientation has a quartic small-support tail

Scope: write λ=b>0, h=x·ν, U=E h>0, q=|A|², smooth stable as in Stability S6–S10, E normalized Gaussian boundary expectation. No S4 or convexity needed. Assume h,1 and bounded Lipschitz compositions of h with at most linear growth are admissible for integration and even stability (automatic smooth compact; the weighted cutoff bounds of Stability S6 suffice: ∫(1+|x|²)(1+q)<∞, |∇h|≤|A| |x|, and capacity cutoffs). Then if 0<b≤U/2, with a universal constant,
E[(1+q) 1_{h≤r}] ≤ C ((r+b)/U)^4    for b≤r≤U,
E h_- ≤ C b⁵/U⁴,   E h_-² ≤ C b⁶/U⁴,   E(q h_-)≤ C b⁵/U⁴.
Here h_-=(−h)_+, h_+=max(h,0). Applied with b=O(n^(−1/2)) and U bounded below (via Transport T12), these are small but not zero. In particular E(h_-²)=O(n^(−3)) and the integrated contribution of inward radial normals to angular-radius variation on |x|≥√n/2 is O(n^(−3)) for bounded probability perimeter, by radial slicing.

**Base estimate.** Write Q(f)=E[|∇f|²−(1+q)f²]. Since Lh=2h+b, for c=E f/U,
0≤Q(f−ch)=Q(f)+4c E h f+c²(bU−2E h²).                      (13.1)
Use f=(r−h)_+ for 0≤r≤A=(2U−b)/4. Its nonnegative support satisfies h≤r, so the added terms have nonpositive sum. Direct integration gives
0≤Q(f)=E[(r+b−rq) f−2f²].
For G₀(r)=E f² this implies (r+b)G₀′≥4 G₀ and G₀(A)≤(A+b)²/4. Thus G₀(r)≤(r+b)^4/[4(A+b)²], implying
P(h≤r)≤C((r+b)/U)²   (0≤r≤U),
by using G₀(2r+b) for small r and the trivial bound otherwise. At r=0 also 2E h_-²≤b E h_-, so E h_-≤(b/2)P(h≤0), E h_-²≤(b²/4)P(h≤0). In particular E h_-=O(b³/U²).

**Laplace bootstrap.** Let G(t)=E exp(−t h_+), 1/U≤t≤1/b. The preceding tail bound and integration of the distribution function give G(t)≤C/(tU)², also with t replaced by t/2 or t/4 (change C). Use
f=e^(−th/2) for h≥0,     f=1+t h_-/2 for h<0.
Then E f=G(t/2)+(t/2) E h_-≤C/(tU)², and E h f≤C G(t/4)/t. Hence (13.1) implies Q(f)≥−C/(tU)^5. To compute the gradient term use ψ(h)=(t/4)e^(−th) on h≥0, ψ=(t/4)(1+t h_-) on h<0. Its derivative is −(f′)², so E |∇f|²=E ψ(h)Dh=E ψ(h)[(1−q)h+b]. For h≥0, Q integrand after this substitution is [(th+tb)/4−1−q(1+th/4)]e^(−th). On h<0 put y=t h_-; the expression is
tb/4−1 + (tb−5)y/4−y²/2−q(1+3y/4).
Consequently
−C/(tU)^5 ≤ Q(f) ≤ [−t G′+(tb−4)G]/4 − E[q e^(−t h_+)] −(3t/4)E[q h_-].
Drop the last two terms and multiply the resulting differential inequality by the integrating factor t⁴ exp(−bt). Its upper derivative bound is C U^(−5)/t², integrable from 1/U. Therefore G(t)≤C/(tU)^4 on the full interval. Also −t G′≤C G(t/2)≤C/(tU)^4 there. Reinserting the negative q terms gives
E[q e^(−t h_+)]+t E[q h_-]≤C/(tU)^4.
Taking t=1/r proves the estimates, using the sharper P(h≤0) to return to the r=0 base inequalities for h_-. Level-set conventions at h=0 cause no issue since f,ψ are C¹ and the formulas agree there. This argument does not assert star-shapedness.

## R14. Wrong sign: exclusion of non-diffuse normalized principal curvatures

Assume the half-mass wrong-sign sequence of Stability S10, n→∞, b=O(1/√n), U bounded below by a fixed positive constant as in Transport T12, in the admissible regime of Variations V9–V10. In particular write s=|A|, q=s², m=E s, K=|∇A|²−|∇s|². Use their estimates
E q≤1+b/U, E s³=O(1), E K+E(s−mh/U)²=o(1),
E q²[tr(B⁴)−(tr B³)²]≤C E K,   B=A/s on {s>0}.
The first inequality also follows from the centered dilation test. Then
E q tr(B⁴)→0,   E(s−1)²→0,   E(h/U−1)²→0.
The estimates do not give pointwise pinching. They require the stated curvature identities and the strict half-mass gap for every fixed ambient dimension; this last input is inherited from Chen §7 including the cited classification.

**Finite coordinate obstruction.** No subspaces of uniformly bounded dimension can asymptotically carry all the normals (i.e., E|Π^⊥ν|²→0). Otherwise rotate to the first fixed d coordinates, enlarging the subspace if needed. Condition on these coordinates to obtain a [0,1]-valued even function v. Gaussian slicing and the ordinary Gaussian Cheeger inequality on the remaining variables show ∫min(v,1−v)dγ_d≤C P E|Π^⊥ν|→0. The BV norm of v is bounded by P, by testing horizontal vector fields in Gaussian divergence. Hence a subsequence converges in L¹(γ_d) by ordinary compactness on compact subsets and probability tightness. The limit is a symmetric indicator of mass 1/2 and perimeter ≤liminf P≤1/√π, impossible. In particular m is bounded below: otherwise E q≤√(E s³ E s)→0. Testing each centered entry of ν⊗ν in the stability form and summing gives 1−‖E ν⊗ν‖_F² ≤ 2E q. A PSD matrix of trace one and squared Frobenius norm approaching one has a top eigenvalue approaching one, violating the obstruction with d=1.

**Weighted Poincaré estimate.** For bounded even scalar or ambient matrix field J (use Frobenius norm) put C_J=E(sJ)/m. Using s(J−C_J) in ordinary stability and the scalar equation Ls=2s+b tr A³/s+K/s gives
2E q |J−C_J|² ≤ E q |∇J|² + b E[s³ |J−C_J|²].                (14.1)
This is usable for smooth bounded functions of B,ν and smooth Lipschitz functions of s. For the former sJ is locally Lipschitz in (A,ν) including s=0. Justify the identity on {s>0} by the product rule, or multiply the tensor Simons equation by |J−C_J|² A and integrate there; at s=0 the products vanish and ∇A=0 almost everywhere on that level. Use compact cutoffs ηs(J−C_{J,η}) with C_{J,η}=E(ηsJ)/E(ηs) and E q |∇η|²→0 as in V9. Gradient cross errors vanish by Cauchy when E q |∇J|² is bounded. Thus no unproved E q² finiteness is needed.

For F=tr B⁴∈[0,1], q|∇F|²≤16K. Hence along any subsequence with C_F→ℓ we have E q(F−ℓ)²→0. This convergence holds also in probability: R13 and E(s−mh/U)²→0 imply lim_{δ↓0} limsup P(s≤δ)=0. Suppose ℓ>0. Choose a smooth cutoff χ(F) vanishing below ℓ/3 and equal to 1 above ℓ/2. In the ambient extension Bν=0, form
J=χ(F)(ν⊗ν + B²/F).
Its Frobenius norm is bounded by a constant depending only on ℓ. Intrinsic tangential derivatives of B contribute O_ℓ(K) to q|∇J|². The two off-diagonal normal slots are given by χ(F)(I−B²/F)A acting on tangent vectors, by differentiating Bν=0. Their contribution is at most
C_ℓ q² [tr B⁶−F²] ≤ 4 C_ℓ q² [F−(tr B³)²],
since with probabilities κ_i²/q on the normalized eigenvalues κ_i/s these brackets are variances of the squared variable and the variable, respectively, and squaring is 2-Lipschitz on [−1,1]. Consequently V10 and (14.1) imply J−C_J→0 in probability. On an event of probability tending to one Jν=ν, so E|(I−C_J)ν|²→0 by boundedness. The eigenvectors of C_J with eigenvalue at least 1/2 span a bounded-dimensional subspace by the uniform Frobenius bound, and now asymptotically carry all normals. This contradicts the finite coordinate obstruction. Thus ℓ=0, proving diffuseness.

**Scalar concentration.** For any fixed smooth bounded cutoff function f of s with derivative compactly supported in (0,∞), test J=ψ(F)f(s) with ψ equal to one for F≤1/4 and zero for F≥1/2. On the derivative support for f the Kato estimate of R11 is valid without signs using max_i |κ_i|²/q≤√F, hence q|∇J|²≤C_f K. Estimate (14.1), lower-tail control of s, and F→0 imply f(s) concentrates about constants. Tightness and arbitrary such cutoffs show that any subsequential limiting law of s is a single point s₀>0. Uniform E s³ gives L² convergence to it along that subsequence; h/U then converges to 1 in L². To identify s₀, choose a smooth nondecreasing function w of s vanishing for s≤s₀/2 and equal to 1 for s≥3s₀/4. Integrate D log s=1−q+b tr A³/q+K/q−|∇log s|² against w²ψ(F)². On its support E|∇log s|² and the squared gradient of the multiplier are O_{s₀}(E K)=o(1), by the same Kato bound away from zero and F≤1/2. The cubic term is ≤b E s in absolute value. Cutoffs as above are legitimate since s≥s₀/2 on the support. Thus 1−s₀²=0. Every subsequence has this limit.

R15 and subsequent notes: a companion research note (ambient flow extension and wrong-sign displacement).
