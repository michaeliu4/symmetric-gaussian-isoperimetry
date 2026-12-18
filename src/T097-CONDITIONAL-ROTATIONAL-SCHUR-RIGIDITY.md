# T097. Conditional strictness of the opposite stability face

The following is Transport's T97, using [T096](T096-STRICT-NORMAL-RESIDUAL-MATRIX-AND-SKEW-IDENTITY.md). The coordinator checked the homogeneous conic obstruction, the distinction between a constrained null test and an unforced Jacobi function, and the pressure/parallel reduction. When the shape and normal moment matrices commute and the null vector is taken as a joint eigenvector, the parallel condition holds. For any parallel null vector (v=cp), the size condition (bc>1) follows for (b>sqrt2-1): with (t=p^\top T p, s=p^\top S p), one has (ct=1+s), and (bcle1) would give (tge b(1+s)). Cauchy then yields (b^2le s(1-s)/(1+s)le(sqrt2-1)^2). This covers the current pressure ranges in the parallel case. No commutation hypothesis is available for general contacts.

## T97. Equality on the opposite Schur face: rotational exclusion when the forcing aligns

Let d=n−1≥2 and retain T96. Define
    N=C I−b(T⁻¹+T⁻¹S+ST⁻¹)−R.
Suppose Np=0, |p|=1. Write v=T⁻¹(I+S)p and g=x·v−ν·p. The centered even vector gν−p is null for Q, by the argument for (96.1). Therefore **L(gν−p)=bv−2p**, not necessarily zero: it is constant by polarization, and its normal component agrees with that of bv−2p by direct differentiation. The equivalent tangential identity is
    (2A−bI)Πv=[2A²+(q−1)I]Πp.                                                 (97.1)
Also E[u gν]=(bU/2)v by testing against u, since Lu=2u−b. Thus
    U |bv−2p| ≤ 2√(Var u E|gν−p|²).
A useful reformulation of (97.1), with Ω=A−(b/2)I on tangent spaces, F=x·(v−bp/2)−ν·p and Φ=q−1+b²/2, is
    2Ω∇F=ΦΠp.
In particular Φ vanishes where F is critical and Πp≠0. The pointwise Simons drift of Ω is −(ΦI+bΩ)A.

**Conditional conclusion.** If v=c p and bc>1, the core must be round. In particular this holds if the null tests are *unconstrained* Jacobi fields, namely bv=2p. The same conclusion holds for parallel v in any case where Πp is known to be principal and the conic below is irreducible. The parallelism and size hypotheses are not inferred from (96.1).

Indeed the positive curvatures corresponding to nonzero components of Πp satisfy
    2κ²−2cκ+bc+q−1=0.
If two distinct roots occur, they sum to c and their squares sum to c²−bc−q+1. Hence 2q≥c²−bc+1. Reality of the roots requires 2q≤c²−2bc+2, forcing bc≤1. Thus Πp is principal wherever nonzero.

Here strict positivity of A also follows from the standard minimum principle. For completeness, the smallest eigenvalue satisfies D κ_min≤κ_min in the support sense: test A on an eigenvector extended by radial parallel transport at the contact point, and use the tensor drift DA=(1−q)A−bA² and A≥0. Indeed any smooth function touching the smallest eigenvalue from below touches this upper support from below. The strong minimum principle gives strict positivity since comparison with a maximal enclosing origin-centered sphere gives a point with positive definite A. Equivalently one can invoke the strong minimum principle for nonnegative tensors. Thus the normal map is a diffeomorphism.

Now the levels s=x·p strictly between the poles are connected by convexity and d≥2. On each level ν·p is constant since ∇(ν·p)=AΠp. Denote this value by σ(s). In the perpendicular hyperplane, the support of the horizontal slice in a fixed direction has derivative −σ(s)/√(1−σ(s)²): differentiate at its unique contact point, whose normal is σ(s)p+√(1−σ(s)²) times that unit direction in the perpendicular component. As the slice shrinks to the top pole, the support differences between directions converge to those of a singleton. Therefore each slice is a sphere about the same transverse center, which is zero by central symmetry. The body is rotational.

For the last step use the parent's conic argument. Write θ for the Gauss angle from p, h the support, κ the meridional curvature, λ the transverse curvature of multiplicity d−1, a=1/κ, r=1/λ. Then
    h=b+κ+(d−1)λ,    a=h+h″,    r=h+cot θ h′,    r′=cot θ(a−r),
    3κ²−2cκ+(d−1)λ²+bc−1=0.
If r is constant the first derivative identity gives a=r, and the smooth centered body is round. Otherwise on some open arc with cot θ, h′ and r′ nonzero, regard h as a function of r. Then z=cot² θ satisfies the rational identities
    z=(r−h)/(h_r(a−r)),       (a−r)z_r+2(1+z)=0.
The conic is irreducible over the complex numbers because a nonconstant real arc precludes a radius-zero conic after completing the square. Hence these rational identities hold on its complex branches. As r→0, on either branch κ∼k/r, k²=−(d−1)/3, a−r∼(1/k−1)r, h∼(k+d−1)/r. The branches are meromorphic there (use the quadratic formula), so z→k/(1−k) and z_r stays bounded. The second identity would require 2/(1−k)=0, impossible. This rules out nonconstant r. At the resulting sphere T=(R_s/n)I, S=I/n with radius R_s, the kernel condition gives R_s²=d+2 by substitution into (96.1). This is the upper stability edge.

**Nonparallel obstruction, unfinished.** Suppose v=a p+δ e, e⊥p a unit vector, δ>0. In the Gauss plane ν=p cos θ+e sin θ, 0<θ<π, use c=a−δ cot θ, so Πv=cΠp. On c<0 the positive root in the argument above is unique, hence the unit vector e₁=−p sin θ+e cos θ is principal. If using the standard analyticity of Gaussian stationary sheets, the same is true along the whole open arc by continuation; the Gauss inverse is analytic by positive curvature. For any transverse eigenvector eᵢ with curvature λ write κ=A(e₁,e₁). Differentiating the *full* (97.1) in the eᵢ direction gives
    2(c−κ−λ)(−sin θ)(∇ᵢA)ᵢ₁
      = λ[(v·ν)(2λ−b)−(p·ν)(2λ²+q−1)].
As c goes from −∞ to +∞ each ordered transverse eigenvalue encounters c=κ+λ. At any such encounter the meridional root equation also holds at λ, and v·ν−c(p·ν)=δ/sin θ≠0; thus λ=b/2 and q=1−b²/2. This is only a necessary condition. No proof that v must be parallel to p, that the crossings synchronize, or that such a nonparallel null direction is impossible is claimed.
