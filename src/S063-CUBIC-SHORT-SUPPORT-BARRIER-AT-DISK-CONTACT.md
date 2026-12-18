# S63. A cubic short-pole barrier at any disk departure

For this section K is a compact smooth centrally symmetric convex stationary core of arbitrary ambient rank, H=u−b, b>0. Let m be its interior Gaussian mass and P its probability perimeter. If
    .747≤B≤.927,    b≤B,    p=P/m ≤ p*(B):=.651+.78(.927−B),
then the symmetric support of K in every direction is strictly greater than 3B/2. In particular this holds with B=max(b,.747) for an actual contact with the disk profile on [τ₂₃,τ₁₂] and b≤b₂(m)=r₂(m)−1/r₂(m), including the first possible nonplanar departure in [S58](S058-EXACT-SLAB-SWITCH-AND-OPEN-DISK-SIDE.md). No stability, coordinate symmetry other than central symmetry, or projective input is used in the support estimate.

**Test.** For any unit e put X=x·e, z=ν·e, a(s)=s+s³/8, g(s)=√(2/π) exp(−s²/2), F(s)=∫₀ˢ g. The ambient Gaussian divergence of e F(X)/g(X) is 1, so E[z F(X)/g(X)]=m/P. Surface integration by parts using D X=−X+bz gives the exact identity
    0=E[1+X a(X)−a′(X)+a′(X) z²−(b a(X)+p F(X)/g(X)) z] .
With Y=X², M(Y)=F(X)/(Xg(X))=∑_{j≥0}Y^j/(2j+1)!!, the bracket is strictly positive for 0<|X|≤3B/2 provided
    B(1+Y/8)+p*(B) M(Y)<D(Y):=√[(5+Y)(8+3Y)]/4 .                 (63.1)
Indeed this is precisely negativity of the upper discriminant bound, since 1+X a−a′=Y(5+Y)/8 and a′=(8+3Y)/8. At X=0 the bracket is nonnegative. As not all X vanish on the boundary, every symmetric support radius exceeds 3B/2.

**Elementary scalar details.** The left side of (63.1) minus the right is convex in Y since M is convex and D concave. At Y=0 the left side is at most .927+.651=1.578<√40/4. At Y=9B²/4 the derivative of that difference with respect to B equals
    1+27B²/32−.78 M(Y)+(9B/2)[p*(B) M′(Y)−D′(Y)] .
The first three terms together are concave in Y, and exceed .17 at both endpoints. As D′ is decreasing it is <.445. Also
    M′(9B²/4)≥.637+(B−.84).
This follows by convexity in B and the tangent at .84, where the value lies in (.63752,.63754) and the B-derivative in (1.0032,1.0033). Multiplication of the linear lower bound by p* gives a concave quadratic whose endpoint values exceed .43. Hence the whole derivative is positive. At B=.927 the gap in (63.1) exceeds .005, proving the estimate. These endpoint checks need only M(9·.747²/4)<1.546, M(9·.927²/4)<1.981 and the indicated tangent bounds. All follow from the displayed positive series through j=12 and its first two derivatives, bounding each tail by twice its first omitted term on 0≤Y≤2.

**Application.** At a disk contact P=r₂ exp(−r₂²/2), m=1−exp(−r₂²/2), with r₂∈(1.44157,1.56530) by the two crossing locations. Thus B=max(b,.747)≤.927, r₂≥R(B), R(B)−1/R(B)=B. Write p₀(B)=R(B)/(exp(R(B)²/2)−1). It decreases and is convex here: with d=1+1/R²,
    p₀′=−p₀(B+p₀)/d,     p₀″=p₀[(B+p₀)(B+2p₀+d′)−d]/d².
Use p₀≥.650, d<1.483, d′=−2/(R³+R)>−.46. Since p₀(.747)<.790 and p₀(.927)<.651 (elementary exponential series), the line p* dominates p₀ at both endpoints, hence throughout. This gives the asserted bound p≤p*. In particular r_min>3b/2 for any compact nonplanar core at the first possible disk departure. The conclusion on its own does not exclude such a core.

S63 scalar precision: for the >.005 gap at the last endpoint take M(9·.927²/4)<1.9805 by the same series (the coarser <1.981 alone gives >.0047, also sufficient).
Internal audit: exact stationary identities and pressure intervals were rechecked. The displayed positive-series check gives final-end gap >.00519. The result is a support lower bound; it does not rescue the earlier sign-incomplete divergence claim.
