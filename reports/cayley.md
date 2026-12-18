# General Cayley mechanism: proof-facing verification

Checked 2026-12-17 against the frozen source `base-edition`. Relevant originals are S98zg-CAYLEY-AND-TWO-SIDED-BOTTOM-RANK-APERTURE.md, S98zh-CORRECTED-BOTTOM-RANK-NECESSARY-ESTIMATES.md, S98zt.md, S98zzzc-SIGNED-CENTERING-N18.md section 1, S98zzze-N20-TWO-DISPLACEMENT-PASSES.md section 1, R280 section 2, R285 sections 1–2 and R286 section 2. No required file was missing. Exact elementary checks are in `replays/midlow/cayley/check.py` and `check.log`; all pass.

**Verdict.** The general Cayley variance and spectral-transfer mechanism is valid under the hypotheses below. It does not require the old bottom-rank assumption `d a²<=1`. The corrected dimension term is retained by S98zzzc, S98zzze, V217 and R296. No unresolved analytical gap was found in this mechanism. R27 is a separate source of the mean-matrix lower bound; its proof is not imported into this verdict.

## 1. Precise hypotheses and normalization

Let the core be the smooth compact boundary of an origin-symmetric convex body in R^(d+1), with outward normal nu, support u=x·nu and shape A=dnu extended by zero in the normal direction. Assume stationarity

`tr A = u-b`, with b>=0,

ordinary Gaussian stability on even mean-zero scalar speeds, and the spare-line consequence

`Q1(f)=E(|grad f|²-q f²)>=0`

for odd scalar speeds, where q=tr A² and E is normalized Gaussian surface expectation. The spare-line premise is available for the genuine dimension-free winning contacts; it is not an assertion about arbitrary fixed-dimensional minimizers.

Write

`U=Eu`, `a=1/U`, `epsilon=a²`, `B=b/a`, `h=u-U`, `F=h/a`, `p=au`,

`S=E|x-U nu|²=d+B-U²`, `e=A-a Pi`, `D_curv=E|e|²`,

`Lambda=1-Eq-ab`, `ell=Lambda/(a⁴ S)`, `v=EF²/S`.

Here ell is the **scalar normalized dilation defect**, not the centered random squared radius. In the nonround case S>0, the exact identities and ordinary stability give

`D_curv=a²S-Lambda=a²S(1-epsilon ell)`, `0<=2v<=ell`.

The augmented shape is `T=A+a nu nu^T`; its normal eigenvalue is a. Set

`C=ET`, `Psi(T)=2a(T-aI)(T+aI)^-1`, `Y=Psi(T)`.

The parameter a is constant on the given boundary. Y is an even ambient symmetric-matrix field, annihilates nu, and its centered entries are admissible ordinary tests. None of the pointwise spectral comparisons below changes this tested field.

## 2. Strict convexity and the logarithmic budget

The intrinsic Simons identity is

`D_gamma A=(1-q)A-bA²`.

Convexity initially gives A>=0. The least principal curvature is a viscosity supersolution of `-D_gamma rho+c rho>=0` for some bounded c>=1: a lower touching scalar test also touches the quadratic form A(v,v) in a unit extension of a least eigenvector whose first covariant derivative vanishes at the contact. At a farthest point from the origin,

`Hess(|x|²/2)=Pi-uA<=0`,

so every principal curvature is positive there. The strong minimum principle on the connected compact boundary gives A>0 everywhere. Thus log det A is smooth, has no singularity, and can be integrated directly. There is no unproved inverse-curvature integrability assumption.

In a principal frame, integrating its drift gives the exact nonnegative quantity

`J0 = E sum_(i,j,k) (nabla_k A_ij)²/(kappa_i kappa_j)`

`   = d(1-Eq)-b(U-b) = ab S+d Lambda`.

In particular

`J0/(epsilon S)=B+d epsilon ell`.

The last equality is the dimension correction. Replacing it by B+ell would need d epsilon<=1 and is **not** done in the later general applications.

## 3. Hinge and derivative cost

For f=F_- and m=Ef, the support equation gives

`Q(F,f)=E(W0-S)f=-Q(f)`, where `W0=|e|²/a²`.

The centered test f-mp has mean zero. Since `Qp=-2p+ab`, `Ep=1`, and p<=1 on the support of f, its stability inequality yields

`Q(f)>=-4m E(pf)+(2Ep²+ab)m²>=-2m²`.

Consequently

`H_-:=E(f W0)/S <= m+2m²/S <= sqrt(ell S/8)+ell/4`.

The last step uses EF=0, hence m<=sqrt(EF²)/2, and 2v<=ell. These are Lipschitz negative-part tests; approximation is legitimate on the compact smooth boundary. No small-pressure, rank or entropy estimate is needed.

The intrinsic derivative of Y has coefficient

`4a²/[(kappa_i+a)(kappa_j+a)]`

on nabla_k A_ij. Because `(kappa+a)²>=4a kappa`, its integrated squared norm is at most a²J0. Passing to the ambient matrix derivative adds **exactly** `2 tr(A²Y²)`. Pointwise, with `Z=tr(A e²)`,

`tr(A²Y²)<=min(a Z,4a²|e|²)`

`             <=a²u Z+4a³ h_- |e|²`.

For p<1 the latter follows by taking the convex combination with weights p and 1-p; for p>=1 use the first bound alone. Thus the moving tangent plane is paid for explicitly.

The odd position trace is

`Q1(x)=J0-2E(u tr A³-q)>=0`.

Using `E(u tr A³-q)=E(uZ)+Lambda-a²Eh²` gives

`2E(uZ)<=J0-2Lambda+2a²Eh²<=J0`,

where the last step follows from Lambda>=2a²Eh². This is the only spare-line input needed for the variance estimate. It does not use the withdrawn stronger coefficient in the old S98zh section 6.

Combining the intrinsic and ambient parts therefore gives

`E|nabla_ambient Y|² <= 2a²J0+8a⁶ S H_-`.

## 4. The general dimension-aware variance lemma

Put `V_Y=E|Y-EY|²`. The pointwise bounds `|Y|<=2|e|` and Jensen imply

`|Y-EY|²<=8(|e|²+D_curv)<=8(|e|²+a²S)`.

Also `1-q=a²(B+S)-2ah-|e|²`. Completing the resulting scalar square yields, pointwise,

`(1-q)|Y-EY|² <= a²(B+2S)|Y-EY|²+8a²h²`.

Ordinary even stability on all centered ambient entries now gives

`[2-epsilon(B+2S)] V_Y`

` <= epsilon² S [2B+(2d epsilon+4)ell+8epsilon H_-]`.

This statement retains d exactly. If the coefficient on the left is positive, divide by it. For numerical ceilings `S<=s`, `epsilon<=e0`, `B<=Bplus`, use

`H_-<=1/8+(1+s)ell/4`,

and obtain

`V_Y/(epsilon²S) <= U0+V0 ell`,

`U0=(2Bplus+e0)/[2-(Bplus+2s)e0]`,

`V0=[2d e0+4+2e0(1+s)]/[2-(Bplus+2s)e0]`.

All numerator coefficients increase with the enlarged nonnegative bounds and the denominator decreases, so this substitution is legitimate when its displayed denominator stays positive. These are precisely the formulas in S98zzze section 1, V217 section 1 and R296 section 2. S98zzzc has d=17, hence the coefficient 34epsilon; V217 has d<=19, hence 38e0. The normalization of the dimensionless Cayley matrix eta(T/a)=Y/a is

`Var(eta(T/a))=V_Y/a² <= epsilon S(U0+V0 ell)`.

No factor of a or S is missing in R296's use of this bound.

For the older optional transfer through Psi(C), the exact resolvent identity is

`(EY-Psi(C))(C+aI)=-E[(Y-EY)(T-C)]`.

If C>=caI, Frobenius Cauchy gives

`E|Y-Psi(C)|² <= [1+D_curv/((1+c)²a²)]V_Y`.

The paired transfer below avoids that extra loss and is the operative later route.

## 5. Paired spectral transfer without commutation

Assume the independently supplied mean lower bound `C/a>=cI`, c>=0. Choose an eigenbasis of the fixed matrix `E eta(T/a)`, with `eta(y)=2(y-1)/(y+1)`. In each basis direction, average the pointwise spectral measure of T/a over the surface. This is a probability law of y>=0, its mean is at least c, and the sum of the variances of eta(y) is exactly `V_Y/a²`. This construction requires no commutation of C with T or with EY.

For a damping parameter alpha>=0, set `psi(y)=(y-1)²/(1+alpha y)`. Its covariance with y satisfies

`Cov(y,psi(y)) >= -K Var(eta(y))`

whenever the negative divided-difference quotient is bounded by K. The factors 1/2 in the independent-two-copy formulas for covariance and variance cancel; there is no extra factor of two.

For independent samples y,z the exact adverse quotient is

`[(1+y)²(1+z)²/16] * (2+alpha-y-z-alpha yz)_+ /[(1+alpha y)(1+alpha z)]`.

For 0<=alpha<=1, hold `(1+y)(1+z)=(1+x)²` fixed. Both y+z+alpha yz and the positive denominator are minimized at y=z=x. Hence the quotient is bounded by

`(1+x)^4(1-x)_+ [2+alpha(1+x)]/[16(1+alpha x)²]`.

For x>=1/3 the final ratio is <=2; the maximum is .32768. For x<=1/3 and alpha<=.2581, the bound obtained at x=1/3 is .308692455419. Therefore **K=.328** is valid on the whole enlarged damping aperture used by V217 and R296. The coarser fixed-sum estimate `(4+alpha)^5/3125` also verifies S98zt's .42 and S98zzzc/S98zzze's .445 at their respective alpha ceilings .20 and .25.

With `W_lambda=E tr[A(A-aPi)²(I+lambda A)^-1]` and **alpha=lambda a**, summing the slot covariances gives

`(1+alpha c) W_lambda/(a³S)`

` >= c(1-epsilon ell)-K V_Y/(a²S)`.

Indeed the raw summed expectations of y psi and psi are respectively `W_lambda/a³` and `S(1-epsilon ell)-alpha W_lambda/a³`. The normal eigenvalue y=1 contributes zero. Thus

`W_lambda/(a³S) >= [c(1-epsilon ell)-K epsilon(U0+V0 ell)]/(1+alpha c)`.

When outward rounding makes the numerator negative, retain W_lambda>=0; replacing the denominator by an upper bound is justified on the positive branch and remains harmless on the negative branch. This explains the explicit convention in V217.

## 6. Shifted tests and consumer interfaces

R285 uses `psi_t(y)=(y-1-t)²/(1+alpha y)`. The same calculation replaces the adverse numerator by

`2(1+t)+alpha(1+t)²-y-z-alpha yz`.

For t=.30, the claimed .60 covariance price on alpha in [.20,.25] follows by the stated low-x bound and positive polynomial controls after taking alpha=.20 on the remaining interval. The .59 comparison at alpha>=.215 is likewise valid. These elementary polynomials were independently expanded and checked with exact rationals.

Writing I for the unnormalized trace spectral law, including its normal atom,

`I1=n`, `I(y-1)=-S`, `I(y-1)²=S(1-epsilon ell)`.

For `U_i=I[(y-c)(y-1)^i/(1+alpha y)]/S`, the exact recurrences are

`(1+alpha)U1=c-epsilon ell-alpha U2`,

`(1+alpha)U0=n(1-c)/S-1-alpha U1`.

With j=alpha t/(1+alpha), substituting these into `U2-2tU1+t²U0` yields exactly R285.2. The use of **n**, not d, in the shifted constant is correct because the augmented matrix has n eigenvalues. Changing damping replaces a by alpha only in these denominators and j; epsilon remains a² and W_lambda retains normalization a³S. This verifies the R286/R296 damping interface.

The separate T133/exterior-clock input combines with the exact identity

`n-r*-S=(U-R*)(U+R*-b)`.

Consequently, if `w<=W_lambda/(a³S)`, the return is

`(n-r*-S)/S > [(aR*)(1+aR*-ab)/(b+omega)] [a ell+omega w]`.

This is the factor and normalization used in the general V217 return. No lower-rank upper bound is implicitly imported by this conversion.

## Evidence and limits

`replays/midlow/cayley/check.py` verifies the paired and shifted divided differences, the exact shifted recurrences, the dimension-corrected variance numerator, covariance constants, and both numerical S98zzze passes. It passes with exact rational arithmetic. The S98zzze pass values `(U0,V0,w,z)` are

* `(1.63660222203,4.89895897122,.399173064085,.148781708945)`;
* `(1.44500806262,4.10949416304,.424954781406,.120876228411)`.

These are inside the stated outward bounds, and both pressure-return slopes/intercepts pass. V217's two Cayley substitutions were already independently checked in `replays/midlow/bootstrap15/interfaces.py`; they were not repeated here.

This closes the **general** variational mechanism inherited by V217/R296: strict convexity for log det, the hinge, ambient derivative cost, corrected dimension term, paired noncommuting transfer and shifted/damped normalization. It assumes the smooth compact convex stationary core, its ordinary and permitted spare-line stability, and the separately checked R27/pressure-clock inputs. R296's later row-specific arithmetic and R298's further size-biased variance/mean-threshold refinements remain with their assigned audit; they are not consequences of this report alone. The old small-pressure exclusion claims, entropy estimates and optional cubic companions in S98zh are not needed for this mechanism and have not been promoted by this check.

No source file or accepted claim was changed.
