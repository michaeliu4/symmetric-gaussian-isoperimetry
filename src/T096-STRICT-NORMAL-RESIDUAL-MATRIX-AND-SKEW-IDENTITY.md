# T096. Strict matrix reserve and corrected skew identity in Gaussian contact stability

This is Transport's T96 in the [S091](S091-LOEWNER-SCALAR-REDUCTION-FOR-ANGULAR-TENSOR.md) notation. The coordinator independently cold-checked the block Gram identity, the nonround strictness argument without assuming pointwise positive curvature, and the corrected sign in the trace-minus-skew identity below. This is a qualitative reserve, not a quantitative exclusion at any additional rank.

## T96. Strict residual compression for a nonround stationary core

This section changes matrix notation to match Stability's S80. Keep the compact smooth convex centrally symmetric Gaussian stationary body, ordinary even volume stability, and b>0. Put T=E xνᵀ, S=E ννᵀ, C=3−Eq, B=ST⁻¹, Π=I−ννᵀ, D the surface Gaussian drift, L=D+1+q, and Q the quadratic form of −L. Since T=EA+bS and S is positive definite, T is invertible. No simultaneous diagonalization or coordinate reflections are required.

### Matrix and normal residue

Define the vector field h=ν−Bx and the matrix
    R=E A²−S+b ST⁻¹S.
Then
    0 ⪯ R ⪯ CI−b(T⁻¹+T⁻¹S+ST⁻¹).                                             (96.1)
The first inequality is **positive definite** unless the core is a centered sphere. The trace is S80's scalar reserve, but the normal component of every row has additional content.

Indeed E hνᵀ=0. Since Dν=−qν, Dx=−x+bν, we have
    E qννᵀ=EA²,    E(q−1)xνᵀ=−bS,    E(q−1)hνᵀ=R.
Write Q of a matrix or vector as a sum over entries. For any constant columns a,v, the even vector fields (a·h)ν and (v·x)ν−Tv are mean-zero. The Gram matrix on this family is
    [ R      R T ]
    [ T R    C T²−b(T+ST+TS) ].
In fact Q(fν,gν)=E(∇f·∇g−fg), and integration against x in the latter form gives −b E fν. The first diagonal block follows from −(D+1)h=(q−1)ν+bBν. The cross-block comes solely from centering. The second block is S80. Subtract the first field with a=Tv from the second, and conjugate by T⁻¹ to obtain (96.1).

If a≠0 and Ra=0, each scalar (a·h)νⱼ has zero Q and hence its L-image is constant by polarization against all smooth mean-zero even tests. These constants are entries of E(1+q)(a·h)ν=Ra=0. The identity
    L(hνᵀ)=[(1−q)ν−bBν]νᵀ+2(A−B)A
therefore gives (1−q)a·ν=b(Bᵀa)·ν by contraction with the normal. The Gauss map is onto by compact convexity, so Bᵀa=c a, necessarily c>0 since B is similar to a positive definite matrix. Thus q=1−bc wherever a·ν≠0. Every extremal support **value** is attained at some point with this same q: approximate the extremizing direction by directions with a·ν≠0, take supporting points with those normals and pass to a convergent subsequence. Since u is the support evaluated at ν, the limit has the extremal u and the asserted q. At these extrema Du=(1−q)u−b=b(cu−1). Taking its signs gives min u≥1/c and max u≤1/c, forcing the centered sphere. This proves strictness without assuming an everywhere invertible shape operator.

### Exact skew and trace split

Set g=h·ν, Y=ΠBᵀν, R₀=tr R=E qg. Then
    Q(g)−Q(h∧ν)=2E(|Y|²−g²)−R₀,       Q(g)/n+Q(h∧ν)/2≤R₀,
    E g²−R₀/2 ≤ E |Y|² ≤ E g²+(n+1)R₀/2.                                         (96.2)

Here h∧ν uses entries indexed by i<j without doubling. The middle inequality is the orthogonal trace, alternating, and symmetric trace-free decomposition of Q(hνᵀ)=R₀, discarding only a nonnegative mean-zero even family. For the first identity put c=ν·Bν. Then
    ∇g=Ah−Y,         divγ Y=tr(BA)+bc−1+g,
    Lg=1+q−bc−2 tr(BA).
Moreover E h·Bν=0 and
    Q(h∧ν)=−b E(cg)−2 E⟨Ah,Y⟩
by taking the antisymmetric part of the L identity above. To spell out the sign, the b term before averaging is b⟨Πh,ΠBν⟩, and the BA term is 2hᵀ(BA−ABᵀ)ν=−2⟨h,A Bᵀν⟩. Substitution of ∇g and weighted divergence, using E g=0, gives the claimed difference. Since −2R₀≤Q(g)−Q(h∧ν)≤nR₀ this proves (96.2). These exact identities leave open a uniform lower bound for the nonround reserve in terms of spectral anisotropy; positivity alone does not exclude additional ranks.
