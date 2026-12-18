# Direct identities audited for the G213–242 replay

All variables below are local to the indicated argument.

## Perspective used by the angular quadrature

Write `Q(D,E)=D f(E/D)`, where `f(t)=t/(1−exp(−t))` for t>0.
Then

    f''(t)=exp(−t)[t−2+(t+2)exp(−t)]/(1−exp(−t))³≥0.

The numerator bracket vanishes at zero, and its derivative is
`1−(t+1)exp(−t)≥0`. Moreover `f'(t)>0` and
`f(t)−tf'(t)=t²exp(−t)/(1−exp(−t))²>0`.
Thus Q is jointly convex and increasing in each argument, including by
continuity its nonnegative axes. For Q>0 the Hessian of `exp(−A)/Q` is
positive definite: its determinant is `exp(−2A)/Q⁴` and its first diagonal
entry is positive. These facts justify the two distinct convexity steps in
the normal packet estimates. They do not license replacing V by its maximum
when V occurs both in D and E; the packet replay retains the λ endpoints.

## Radial operator from the signed tube integral

Let p=1+s², r=1+xst, R=b/p+2xs/p², A=p/s+bx(s²−1)/p−2x²s/p², and

    k(t)=[−R+(1−bsx/p−2s²x²/p²)t+(s³x/p)t²]/r.

For the smooth density `J(t)=exp(−t²/2−bt)(1+xst)_+^(1/x²)exp(−st/x)`, direct rational expansion gives

    [−x²s²/p ∂ss + A ∂s +1+bR] J = ∂t(k J).

The left side uses derivatives in s; the right in t. Integrating with weight C+(γ/2)sgn(t), the jump contributes −γk(0)=γR. The focal endpoint vanishes because 1/x²>1; Gaussian decay handles infinity. Therefore L Y=γR and L[4(1−Y)]=4[1+(b−γ)R]. This proves the exact ODE used by G214/G220/G229 independently of the older pressure-window statement in R176.

The reproducible rational check in `local-checks.py` uses
`(log J)_s=−st²/r`, `(log J)_ss=−t²/r²`, and
`(log J)_t=−t−b−s²t/r`. Clearing denominators gives zero exactly.

## Error bounds and angular derivative cancellation

For x≤.30, b≤.25342, A≥p/s−.135. Hence A min(s,1/s)≥1−.135²/4>.995. If a=x²s²/p and Z=8 min(s,1/s), then AZ−aZ′≥7.60. With |g|≤1.1 and |E|≤5.6 in millionths, `|AE_s−aE_ss|≤7.3384`; a positive crossing of E_s−Z would remain increasing and contradict bounded E. The same for −E_s. On [.94,1], a≥.469/16, A≤2.14, giving |E_ss|<850 millionths.

Differentiation and elimination of E_ss give exactly

    L E_x=g_x−2g/x+[2p/(xs)+b(s²−1)/p]E_s
                     +[2(1+bR)/x−bR_x]E.

R_x=2s/p²≤.650, the last bracket is positive and <9 for x≥.25, and the former times min(s,1/s) is <16.3. Thus the claimed 200-millionth E_x bound follows. For x≥.14 the displayed G229 weaker 350-millionth bound is valid. Endpoint derivatives vanish by differentiation under the dominated signed integral. The polynomial carriers have the stated exact C1 joins.

## Selector envelope identity

For W>0, A_gap≥0, λ>0 and ξ≥0,

    sup_G≥0 [G/(W+λG/A_gap)−ξG]
        =A_gap/λ (1−sqrt(ξW))_+².

At A_gap=0 take the continuous zero convention. Thus

    G/(W+λG/A_gap)≤K²G/W+(1−K)²A_gap/λ

for 0≤K≤1. Likewise, for E=ξ+.12q>0 and 0≤t≤.040,

    2t sqrt(G)−w t²−.12G≤ξ G/q+(q/E−w)t².

The second identity follows by completing `(sqrt(EG/q)−t sqrt(q/E))²`; in the files ξG/q=ξ qV because G=q²V. No independent selector expectations may be added: these are two separate pointwise comparisons against the same angular balance.

## Mean, cone and rounding checks

The half-line conic test for `A+2Bλ+Cλ²`, λ≥0, is C>0 and A−min(B,0)²/C>0. For `A+Bλ+Cλ²` the denominator is 4C. G223-family and G234-family use these respective conventions correctly.

For any T>0, `2(g+Tη)_+²≥4gTη+2T²η²`. If the positive-part argument is nonnegative the difference is 2g²; otherwise the right side is nonpositive. G238's discarded intercept is therefore legitimate. G239's perspective proof uses `min_{v≥η}(g+Tv)²=(g+Tη)_+²`; checking the affine η-term at η=0 and η=v is sufficient.

In G234 the negative quadratic coefficients of η² and j² make the remainder concave on each line of fixed T=ηd_f+.515sζj. Both coefficients of T are positive for s>0, so each fixed-T section of .68η≤j≤η is a finite segment and the two cone rays suffice. The s=0 face is a limit only.

For the G241/G242 separated certificate, if physical controls B_true≥B_floor and nonnegative support controls A_true∈[A_floor,A_floor+1), then

    B_true A_true≥B_floor A_floor−max(−B_floor,0).

Summing gives the code's matrix correction. All int64 dot-product bounds are checked with unrestricted integer absolute sums before multiplication. The owned G223-family and G234 replay copies add an unrestricted-integer range assertion before converting to int64; no mathematical expression was changed.
