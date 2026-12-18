# Independent frame and centering derivation for k16, n17–27

This audits the **conditional** S98zzza and V190–208 frame estimates and the centering budgets in S98zzza–l. The contact-specific aperture/reciprocal inputs are separately owned by `16-aperture`; the odd spectral/low-mode inputs by `16-odd`. The original R282 polynomial needs the correction recorded in `replays/low/16/R282-correction.md`; the audited consumer spectral constants remain unchanged. No original source or accepted claim was changed here.

Notation in this note follows the moving-frame package: B=b/a, ε=a², p=au, M=E(xνᵀ)/a, N=Eννᵀ, Σ=Exxᵀ=I−N+abM, K=a⁻¹E[(ν/p)xᵀ]Σ⁻¹ and Δ=KΣ−M. In particular B is not R294's ab. The common hypotheses include the stated drift, compactness and convexity, Ep=1, fourth-normal bound Eν_e⁴/p²≤3N_ee², and the aperture tables. The conclusions below are about that actual contact.

## 1. Moments and the fluctuation of the frame

For a unit position coordinate y, the drift equation is Dy=bν_e−y and |∇y|²=1−ν_e². Pair with y w², where w=p⁻¹−1. With C=Ey²w² and Ew²,E|∇w|²≤w₀,

C ≤ w₀+(b²/4)C+2√(w₀C).

The positive quadratic root gives C≤w₀[(1+√(2−b²/4))/(1−b²/4)]²<6w₀ at b≤.254. V194 uses its tighter C<.07671; replacing that with 6w₀ would be too weak to recover its quoted 6.635 fourth-moment cap. This is a necessary numerical distinction, not a defect in V194.

Pairing the same drift with y^(2i−1), and completing b yν−(2i−1)ν², gives the displayed even-moment recurrence. Hölder gives

Ey⁴w² ≤ (Ey²w²)^(6/7)(Ey¹⁶w²)^(1/7),

and |w|≤1/p₀−1 because all p₀<1/2. This establishes the fourth-moment bounds used in V194–208, with the stated C caps when supplied.

For real unit e,f, let x²=N_ee/ε and y=x_position·f. Centering against 1−p gives

|eᵀΔf|² ≤ q₀[ε⁻¹Eν_e²y²/p²−|eᵀKΣf|²]
          ≤ c²x²−q₀|eᵀKΣf|²,

provided q₀≥E(p−1)² and c²≥q₀√(3F), with F bounding Ey⁴/p². Replacing the variance by q₀ is legitimate for the **entire nonnegative bracket**; the subtraction is not added separately. Discarding its negative term proves ΔΔᵀ≼c²N/ε. This Loewner inequality extends to complex vectors and is what V202's numerical-range argument needs.

## 2. Early frame bounds do not assume simultaneous diagonalization

Covariance gives N≽εMΣ⁻¹M. Thus ‖MΣ⁻¹‖≤√(‖N‖/(ε_min s)) when Σ≽sI. In an eigenvector of M, scalar Cauchy also gives the quadratic upper bound on its eigenvalue used in V192. Bounds on M−κΣ follow from

M−κΣ=(1−κab)M+κN−κI

using Loewner bounds and the positive coefficient 1−κab. They do not require M,N to commute. Adding the directional Δ bound and multiplying by Σ⁻¹ proves the direct and centered norms.

The inverse “second chord” is also valid without commutation: from sI≼Σ≼SI one has Σ²≼(s+S)Σ−sSI. Combining with √t≤(1+t)/2 gives the displayed bound on ‖Σe‖. Its difference from i(M_ee−cx) is an upward quadratic in x after substituting M_ee≥m+v₀x². The exact minima checked in `frame_checks.py` are positive.

For the centered inverse, write Σ⁻¹=.983I+T with 0≼T≼t₀I. For Q=M−mI≽0, Cauchy in Q,T gives the V190/V192 lower bound. V196's improvement retains the directional mean in

eᵀMT e=M_ee T_ee+[(M−M_ee I)e]ᵀ(T−T_ee I)e.

The spectral-interval variances bound its loss by √(t₀(M_+−m)v t), with v=M_ee−m. Completing in √t yields the claimed accretivity estimates. V192/V194's required cubics have positive exact Bernstein coefficients on the stated intervals.

If sym K≽(2c)⁻¹I, then |h−cKh|²≤c²|Kh|². Substituting h=K⁻¹e proves ‖K⁻¹−cI‖≤c. This does not require K normal or symmetric. Centered full norms bound the projected columns because Πν=0.

The n17 predecessor was checked separately: its .07 fluctuation, centered norm 1.03, inverse norm 2.20, and inverse projected-column radius 1.225 have positive exact numerical margins. The latter uses the perturbation of M⁻¹, not the n18 inverse estimate.

## 3. Heavy-normal contradiction and the pencil bounds

For V198/V200/V202/V206, the assumed failure N≼X²a²I implies the stated restricted a interval. The R276 scalar lower bound uses

μ(a)=X[√(1−(1−.254²/4)X²a²)−.127Xa].

μ decreases; μ/(1−X²a²) increases on the used intervals. These signs follow directly by differentiating, or by rationalizing the latter to X/[√(1−(1−.254²/4)X²a²)+.127Xa]. The right-hand curvature ratio has derivative, after multiplication by a⁴, equal to a downward quadratic whose minimum on the interval is at its upper endpoint; the independent arithmetic checks verify it is positive. Every two-interval lower/upper contradiction is strict. The M cap follows from the same envelope at a₀.

For V202 n25 the last cut .2237 uses R285's aperture, as the source states; it is not obtained solely from √n₀/X. This input must be retained.

The generalized Rayleigh quotient M_ee/Σ_ee increases with M_ee at fixed N_ee. Therefore its bounds may be taken from the commuting endpoint pencils M₀(N),M₁(N), even though actual M need not commute with N. This gives the bounds on Σ⁻¹/²MΣ⁻¹/². For an upward center shift δ, expansion before estimation yields

‖eᵀ(M−(κ+δ)Σ)Σ⁻¹/²‖² ≤ AΣ_ee−2δM_ee ≤ A−Dx²,

A=h²+2κδ+δ²,
D=Aa₀²+(2δ−At_+)a₀/c_N,

where N≼c_N aM and 2δ>At_+. Cauchy over x gives the V206/V208 full centered norm.

For a projected entry u=|eᵀKf| with f⊥e, retaining the correlated negative term gives

u≤√((A−Dx²)/s)+√(c²x²/s²−q₀u²).

Set y²=x²−s²q₀u²/c²≥0 and apply the same Cauchy bound. The denominator is exactly 1+q₀(1+sD/c²), as in V206. This establishes the tighter **projected** radius; it cannot replace the full radius in V204's KX_* term.

The direct reciprocal-normal estimate used in V206 is independently valid. For r=Eν_e²/p /N_ee, centered Cauchy gives (r−1)²≤q₀(3−r²). The stated ζ bounds its upper root. Covariance then gives

s‖Kᵀe‖²≤(1+2ζ)X²+w_*/a₀².

## 4. Corrected noncommuting resolvent and its variance debit

Let M₀=m(I+2N), Q=M−M₀≽0 and D=I−N+tM₀. Write

R=Q¹/²(I+tQ¹/²D⁻¹Q¹/²)⁻¹Q¹/²,
P=D⁻¹RD⁻¹≽0.

Then the exact identity is

K−K₀=(I−tK₀)RD⁻¹=(I−N−tΔ)P.

The rightmost D⁻¹ is essential. For z=N_ee and V=(N²)_ee−z², completing in √P_ee gives the adverse bound k₀(√V+t_+cX)². Meanwhile M₀D⁻¹ is a function of N: replacing t by t_+ and keeping three positive terms yields h_-+g₁z+g₂(z²+V). The g₂V term pays the variance loss, leaving at most g₂k₀(t_+cX)²/(g₂−k₀). All denominators and claimed debits are checked exactly.

D and its affine lower bound commute because both are functions of N. The inverse-square chord followed by a square-root tangent therefore gives ‖D⁻¹e‖≤D₀⁻¹+c_N z without invoking false operator monotonicity of squaring arbitrary noncommuting matrices. After adding the Δ loss, the coefficient of z remains positive. Substitution z≥a₀²x² yields the published downward-rounded quartics. Their global minima are bounded using their strictly positive quadratic second derivatives and one tangent point. Every inverse threshold is met with a strict exact margin.

## 5. The projected pairing uses a sector angle

For complex unit e, center e* MΣ⁻¹e at m'h', where m'=e*Me and h'=e*Σ⁻¹e. Spectral variances give the first disk radius term in V202; ΔΔᵀ≼c²N/ε gives the second. The bound for x/m' follows from the crossing of m+2ma₀²x² and a₀x²/c_N. It uses c_N=.626 in the strengthened n27 case.

A disk of relative radius δ<1 about a positive real point lies in the sector |Im z|≤δ Re z/√(1−δ²). Consequently, for K=H+J, ‖H⁻¹/²JH⁻¹/²‖≤δ/√(1−δ²). Taking the symmetric part of the inverse gives sym K⁻¹≽(1−δ²)H⁻¹. Cauchy then gives (νᵀKν)(νᵀK⁻¹ν)≥1−δ². Since (Kᵀν)·(K⁻¹ν)=1, twice the projected pairing is at most 2δ². All listed c₁₂ thresholds pass. The improved cross bound is used only with like-signed coefficients; otherwise separate norms are required.

## 6. Signed centering, including the common mean and one radial receipt

Convexity supplies the sign sometimes abbreviated as “by the drift.” Since ∇p=aAX and ∇ℓ=2X, pairing Dℓ=−2ℓ+2B(p−1) with p gives

Epℓ=B Var(p)+a E⟨AX,X⟩≥0,

so ξ=EFℓ/S≥0. Pairing with ℓ gives u₂=Eℓ²/S=2(1−εv)+Bεξ. Cauchy and completion in √v yield u₂≤2/(1−b²/8). These establish the u₂ bounds once the aperture supplies εv.

The odd spare-line test on px gives 2Ep X·∇F≤B EpG. Pairing Dℓ with p² and expanding G=S+ℓ−2F−εF² then yields

0≤Ep²ℓ≤BεS[1+ε(ξ−v)].

The lower sign also follows from the drift, convexity and monotonicity of p². Since ξ−v≤u₂/4≤.505, the radial centering price after its **one** receipt is at most B(1+1.01ε)ξ−ξ².

For r=1+Bεℓ/4, Z=F−Bℓ/4 and φ=(r⁻²−p⁻²)/(2ε), the exact two-mean identity in S98zzzc follows by substituting p=r+εZ; the pointwise difference is a multiple of Z and EZ=0. Expanding 1/r+1/(2r²) about 1 preserves the favorable term −3Bξ/8. Completing the square gives c₂≥−B²u₂/32. The centering cost 2c₁c₂−c₁² is bounded by c_-² on its negative branch, and by 4[(c₁+c₂)/2]_+²/3 on its positive branch.

A uniform elementary bound simplifies the support coefficients. With p²≤t+L, B∈[B₀,B₁], B₁t<2 and r>0, the negative-L ratio satisfies p²/r²≤t. On L≥0 its maximum is R_+=1/[B₀(1−B₀t/4)]. Thus

(p−1)/(2pr²)≤(2/27)max(t,R_+),

(p/r−1)(1.5+.5/r)≤max(2(√R_+−1),(√t−1)(1.5+.5/r_min)).

Using the physical p floor for r_min verifies every support coefficient used in n18–27. The combined ξ quadratics have negative nonconstant coefficients in the active positive-part branch. The constant alternative is bounded by completing the radial square. For n25–27, keeping D_*B⁴ together is necessary; the polynomial (d+B)b_+²B²−B⁴ is decreasing beyond the chosen cut. At n27 the same audit keeps J₀(u₂)²/u₂ rather than separating its second-moment factors. The numerical centering budgets all pass strictly.

## 7. Exact arithmetic record and remaining interface

`frame_checks.py` is an independent Fraction interval calculation, with roots enclosed using integer bisection on a 10⁻²⁴ grid. No floating result decides a sign. `frame_checks.replay.out` records the positive exact margins (299 at this checkpoint). It also checks the n17 predecessor constants. The initial harness tried the weaker 6w₀ bound for V194; its diagnostic is retained, and the final code correctly uses V194's stated tighter C cap.

This derivation validates the conditional frame/centering lemmas and their numerical thresholds. Aperture and odd-spectral conclusions are supplied by the separate audits, including the R282 correction. The central and exceptional scalar comparisons still require their completed exact replays. Passing a matrix or centering test alone does not exclude any contact.

## 8. The shared moving-frame identity and ordinary test were also checked

Only the **exact algebra** of S98zo/S98zr is inherited here; S98zr's numerical exclusion at smaller pressure is not transplanted to k16. With J=−D−q,

Jν=0,  J(px)=−2a²∇Z,  J(pH₀)=−2a²K∇Z.

The first uses the stationary normal equation. The second follows from Dx=bν−x, Dp=(1−q)p−ab and ∇p=aAX. Self-adjointness gives Eν⊗∇Z=0. The normal derivative is exactly

(∇H₀)ᵀν=ΠKᵀν+a∇F/p².

Testing J(pH₀) against νφ proves S98zo (zo.2). Its intermediate identities are product differentiation, with no assumption that K is symmetric. For the cubic primitive,

∇φ=p⁻³∇Z+(B/2)(p⁻³−w)X,

(D+2∇log p·∇)φ=p⁻³DF−a²p⁻⁴|∇F|²+(B/2)(wD₁−2a²w'G)−Ba²w X·∇F/p.

Thus the gradient-square cancellation and q+(a²/p)DF=1−ab/p in (zo.3) are exact. Moreover wD₁−2a²w'G=−divγ(wX); integrating it against p²|H₀|² cancels the remaining X·∇F term and leaves exactly the H₀ block used by S98zzzb. The shift in θ is constant in L, while the ordinary-test primitive remains unshifted. The added integral −Bσp²W·K⁻¹ν vanishes because σ,K are constant and p²W=a∇Z.

For the ordinary even Jacobi form Q, Lp=(D+q+1)p=2p−ab. If m₁=Epf and m₂=Ep²f, ordinary stability applied to pf−m₁p (which has zero mean since Ep=1) gives

−Q(pf)≤4m₁m₂−(2Ep²+ab)m₁²≤2(2m₁m₂−m₁²).

This independently establishes the signed two-mean price used in §6. The ground-state expansion

Q(pf)=E[p²|∇f|²−(2−ab/p)p²f²]

also gives the two displayed ordinary-test terms for f=φ and ℓ. The general radial taper is integrated against p²(L−η)X; it does not change f, the frame or the centering receipt. At its corner ∇L vanishes a.e. on the level set, so the assigned one-sided derivative produces no missing distributional term.

Finally split the retained frame gradient into its normal and tangential rows. Applying Young only to the normal row gives the first square with coefficient B²(1−U)²/(4R); the tangential rows remain available for V204/V207. Substitution ΠK⁻¹ν=pX_*−apΠK⁻¹H₀ gives the second square with coefficient a²B²/(4τ). Its mixed term is exactly W·X_* because K⁻¹K=I. This proves the parameterized reduction used by all n17–27 programs and explains why the later tangential completion is not a second expenditure of the normal-row energy.
