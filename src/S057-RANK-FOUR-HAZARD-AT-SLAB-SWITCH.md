# S57. Rank-four near-contact budget at the planar switch

Assume a smooth compact strictly convex centrally symmetric even volume-stable rank-four core in outward orientation with H=u−μ, u=x·ν, μ>0. Expectations are over normalized Gaussian boundary measure. Let m be the interior mass, P the probability-normalized perimeter, t=|x|², G=t−u², U=Eu, V=Var u. Suppose
    m≥τ₁₂,   P≤j₁(m),   P/(1−m)≥1.56528
as in S56. This is an actual or near slab-contact condition; the hazard lower bound need not hold at arbitrary deficits. Here .70626<τ₁₂<.70627 is the planar switch. Write R−3/R=μ, D=R−U≥0.

**Budget.** S10 gives P/(1−m)≤A₄(μ)=R³/(R²+2), so μ>.848 since A₄(.848)<1.56480. For .848≤μ≤.860, 2.207<R<2.215. I claim
    .0228 D+.0309V ≤ .00320−.28(.860−μ).                    (57.1)
Use G53’s exterior argument in rank four. Put h=U−μ, Q=E|A|², h₀=R−μ, Q₀=h₀/R. Dilation stability gives Q≤1−μ/U−2V/U². The tangent bound for the concave perspective Qh/(h+sQ) gives
    Q₀h₀/(h₀+sQ₀)−Qh/(h+sQ) ≥ [R²(Q₀−Q)+sD]/(R+s)² ≥ [(μ+s)D+2V]/(R+s)² .
Thus S10’s exterior Jensen and the exponential tangent give
    (1−m)/P ≥ L(μ)+D∫K_R W₁+V∫K_R W₂ ,   L(μ)=1/A₄(μ),
where, integrating on y≥0,
    K_R(y)=(1+y/R)³ exp(−Ry−y²/2),   W₁(y)=∫₀ʸ s(μ+s)/(R+s)² ds,  W₂(y)=2∫₀ʸ s/(R+s)² ds .
In z=y/(R+y) the coefficients of zⁱ, i≥2, are R−(2R−μ)/i and 2/i respectively, so
    W₁≥[(μ/2)z²+(2R−μ)z³/6+(2R−μ)z⁴/12]/(1−z),   W₂≥z²+2z³/3+z⁴/2 .
With Mᵢ=∫₀^∞ yⁱ exp(−Ry−y²/2)dy, this yields
    ∫K_R W₁≥R⁻²[μ M₂/2+(2R+5μ)M₃/(6R)+(2R+μ)M₄/(4R²)]>.0228,
    ∫K_R W₂≥R⁻²[M₂+5M₃/(3R)+M₃²/(2R(R M₂+M₃))]>.0309.
For the second, use Cauchy on ∫y⁴/(R+y) against the same exponential. For numerical lower bounds replace R by 2.215, μ by .848 **before** Cauchy (the three positive summands after multiplying the W₂ truncation by K_R decrease in R). At R=2.215 one has .08766<M₂<.08767, M₃>.07870, M₄>.08866 via M₀=(1−Φ(R))/φ(R), M₁=1−R M₀, Mᵢ₊₁=i Mᵢ₋₁−R Mᵢ. Alternating exponential Taylor bounds through indices 28,29 on [0,R], integrated for Φ, with .7978845607<√(2/π)<.7978845609 suffice. Finally −L′(μ)=(R²+6)/(R²(R²+3))>.28 and 1/1.56528−L(.860)<.00320, proving (57.1).

In particular D<.141, |U−2.15|<.084, and EG+V=3−U(U−μ)=D(2R−μ−D)≤3.58D. Consequently
    C=.018 EG+.080 E(u−2.15)²
       ≤.06444D+.062V+.08·.084²≤.0032 max(.06444/.0228,.062/.0309)+.08·.084²<.00962.  (57.2)
For .860≤μ≤.870, Rank R58 independently gives C<.00741, and throughout [.848,.870] gives 1.40≤u≤r≤4.10, where r=|x|.

**Interface to Transport's kernel.** Let B₄(μ)=max_v [j₄(v)+μ(v−1/2)] and W=P+μ(m−1/2). Provided the proposed kernel on these supports yields B₄−W≤PC, the rank-four contact is impossible throughout [.848,.870]. Indeed j₁′(m)≤−1.049<−μ on m≥τ₁₂, hence W≤j₁(τ₁₂)+μ(τ₁₂−1/2). Test B₄ at radius 2.22, where ρ₄(r)=r³ exp(−r²/2)/2>.46541 and F₄(r)=1−(1+r²/2)exp(−r²/2)>.70527, whereas j₁(τ₁₂)<.45980. Thus
    B₄−W>.46541−.45980−.870(.70627−.70527)≥.00474 >.46·.00962>PC .
The budget proof is separate from the kernel and support certificates. Rank R53 and Transport T70 treat higher pressures. No conclusion on unrestricted rank-four rigidity or on non-contact configurations is made here.


The required kernel is now provided by Transport T71, independently audited. The endpoint comparison is used only under the high-hazard contact assumptions above.
