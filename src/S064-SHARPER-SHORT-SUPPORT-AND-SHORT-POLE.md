# S64. Sharper pole barrier, with a triaxial application

Under the exact assumptions of S63, every support radius is in fact **strictly greater than 1.57 B**. Repeat the same identity with a=X P₀(Y), Y=X², and
    P₀=1+.125Y+.023Y²−.005Y³,
    Q₀=a′=1+.375Y+.115Y²−.035Y³,
    F₀=(1+Xa−a′)/Y=.625+.010Y+.058Y²−.005Y³ .
All three are positive on [0,2.12]. For this range
    M(Y)≤M₀(Y)=1+Y/3+Y²/15+Y³/105+Y⁴/945+Y⁵/8600
by geometric comparison of the positive tail from degree 5 onward (ratio at most 2.12/13). The needed discriminant estimate is
    D₀(Y,B)=4Q₀F₀−[B P₀+p*(B)M₀]²>0   for   0≤Y≤(1.57B)² .
For fixed Y, D₀ is concave in B. Thus only B=.927 and B=max(.747,√Y/1.57) are needed. The following short rational details give an elementary check; all decimals denote exact rationals. For each polynomial D in the first column, substitute the interval as [l,l+h], write D(l+hz)=∑c_i z^i and take ∑_{i≤j} c_i binom(j,i)/binom(d,i) for 0≤j≤d. The listed lower bounds hold for every such coefficient, proving positivity by the binomial theorem.

| D | interval | d | coefficients exceed |
|---|---|---:|---:|
| D₀(Y,.747) | [0,(1.57·.747)²] | 10 | .099 |
| D₀(Y,.927) | [0,.25] | 10 | .0032 |
| D₀(Y,.927) | [.25,(1.57·.927)²] | 10 | .0043 |
| D₀((1.57B)²,B) | [.747,.927] | 22 | .006 |

For example the last row is decreasing from .0993095… to .0060746… . In the second row the minimum occurs at j=7, where it exceeds .003246. This proves the claim by S63.

**Triaxial implication, conditional on the indicated local inequality.** Consider a rank-three compact triaxial core at a first disk departure. At a shortest pole write u=min support, v₁=1/u, v₂≥v₃ its two positive principal curvatures, H=v₂+v₃=u−b. Then
    v₂(b−2v₂)<(4v₁−3v₂−v₃)(H−b/2).                              (64.1)
Indeed left minus right is at most H²/2−(4/u−H)(H−b/2), maximizing the concave dependence on v₂ at H/2. After multiplication by u this upper bound is the convex function
    T(u)=u(1.5H²−.5 bH)−4H+2b
on 1.57b≤u≤R₃(b). The lower bound on u is now proved; the upper bound follows at a minimum of support from B=A⁻¹≽u I, or averaging. At u=1.57b the polynomial is .3176895 b³−.28b<0 for b≤.927, while at R₃−2/R₃=b it equals b−2/R₃<0. This proves (64.1). Thus any angular extreme forcing the reverse of (64.1), as in Geometry’s short-pole calculation, cannot occur. This argument alone does not exclude a different extreme elsewhere.

Internal exact rational coefficient minima: .0993095659, .0032463212, .0043980444, and .0060746691 (shown truncated).