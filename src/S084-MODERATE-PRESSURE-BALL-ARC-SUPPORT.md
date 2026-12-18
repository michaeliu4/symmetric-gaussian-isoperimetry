# S084 (Stability S77). Support bounds at the moderate-pressure shoulder of χ₃

Under the stationary compact convex [G074](G074-RANK-THREE-BALL-ARC-CONTACT-APERTURE.md) hypotheses, suppose additionally that .50≤b≤b₊ and max |x|≤12.7. The following lower supports hold in all directions, in any effective dimension. The columns are b₊,R, then 10¹⁰(A₁,…,A₁₀,H₁,…,H₅).
    0.540 2.14  7794067527 10000837032 -47343124680 241912183689 -435095715514 194411016199 506410698165 -990000000000 726342157336 -200060767188 22400 2426175811 -23572710827 73861099399 -80505417586
    0.545 2.10  7463214007 8880563783 -39762510696 199625574777 -331120488864 53499818452 600954848572 -990000000000 688357095473 -184395760134 16687 2085287876 -20307269658 63903066816 -70313559141
    0.550 2.05  7046237701 7832266789 -34709503859 171515828466 -264720771472 -34591069431 659473648946 -990000000000 665677052105 -175061854833 47691 1823221484 -17835809364 56595941336 -63405589861
    0.555 2.02  6824744677 6820493582 -26064953279 125436085042 -153095834071 -180361454370 752851357710 -990000000000 630681436840 -161227348518 11405 1539202414 -15061490020 47818222538 -53632996822
    0.560 1.98  6508876863 6928917258 -34499149972 165854281465 -245698217434 -61622274163 675709971079 -990000000000 659098915901 -172146847982 12367 1730333974 -16835946393 52893776117 -57993445294
    0.570 1.90  5898280851 5693616169 -27950250323 127849448098 -157054371433 -171764458055 744324462678 -990000000000 633511117891 -161862587580 25154 1369001283 -13261866318 41570573074 -45665745813

In each row min u>R. In particular the stated diameter-side assumption is available in ranks 8–10 on the indicated pressure ranges by R84/R87. No assumption about mirror axes is needed.

**Proof.** Use [G070](G070-SUPERHARMONIC-NORMAL-SHORT-SUPPORT.md) with just f(z)=z. For a putative direction with |s|≤R put t=s/R, z=ν·e, x=t², a=s(1+ΣA_i x^i), h=ΣH_j(t^{2j+1}−t¹³), q=tr A², p=P/m. By S74 and the decreasing ratio on the χ₃ branch, .785≤p≤.85588 (at the upper knot use r₂<1.442 in the χ₂ ratio). Since 0≤q≤(12.7−.5)²<150, the exact equality
    E[1+sa−a′+a′z²−(ba+p s M(s))z+z{h″(1−z²)−h′(s−bz)+q h}]=0
is impossible if the bracket is positive off s=z=0. The geometric signs rely only on the elementary normal Jacobi equation; primes here are in s, and M is the S63 Gaussian series. It suffices by symmetry to consider t≥0. Let H₆=−Σ_{j=1}^5 H_j. The coefficient tests below give h≥0 there. Thus for z≥0 take q=0, p=.85588 and
    M₊=Σ_{i=0}^9 s^{2i}/(2i+1)!! + 1.27 s²⁰/21!!
as an upper bound since 2.14²/23<.20. For z≤0 take q=150, p=.785 and M₋ the same polynomial with 1.27 reduced to 1 as a lower bound. Check both .50 and b₊ in either case by affinity.

Here are details of the rational sign test. For ε=±1 the resulting lower bracket at z=ε t v, divided by t², is
    R²+v²−ε R v(b+p M_ε)
    +Σ_{i=1}^{10} A_i {x^i[R²−εRbv+(2i+1)v²]−(2i+1)x^{i−1}}
    +Σ_{j=1}^6 H_j {ε v (2j+1) 2j x^{j−1}(1−xv²)/R²
                       +x^j[ε v (q−2j−1)+(2j+1)bv²/R]}.
This is for the triangle |z|≤t. For the other triangle substitute x^i v^j ↦ y^i w^{2i+2−j} (y=z², w=t/|z|), giving the bracket divided by z². Take tensor Bernstein coefficients in degrees (14,9) and (14,24) respectively, with four equal pieces in the first variable and knots 0,.70,.92,1 in the second. Explicitly apply B_i as in S76 with 64 replaced by the degree in each variable separately. All coefficients for the minus sign are ≥.99 (even using M₊ there as a diagnostic, though the lower bound requires M₋). For the plus sign they exceed, in row order,
    .00224,.001668,.004769,.001140,.001236,.002515.
Moreover h/[t³(1−x)]=Σ_{i=0}⁴(Σ_{j=1}^{i+1}H_j)x^i has degree-14 coefficients on the same four equal pieces each exceeding .0000011. This proves the bracket signs and hence the support bounds.

Independent exact replay reproduced all signs in both angular triangles, both pressure endpoints, both normal signs and all six short-support rows, including positive-sector minima above .00114047 where tight. This requires the stated circumradius aperture, not a restriction on the rotational symmetry group.
