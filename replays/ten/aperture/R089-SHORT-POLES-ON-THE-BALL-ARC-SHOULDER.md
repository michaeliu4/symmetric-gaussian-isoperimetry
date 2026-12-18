# R089. Rank-independent short supports at moderate pressure on the ball arc

Rank's R90, with S77 meaning [S084](S084-MODERATE-PRESSURE-BALL-ARC-SUPPORT.md) and the simplified two angular triangles as in [S085](S085-BALL-ARC-CONTACTS-RANKS-EIGHT-NINE-AT-0638.md). All four tests were rerun with exact BigInt arithmetic by the coordinator and by Rank; see [replay](R089-rational-short-pole-replay.js) and [output](R089-rational-short-pole-replay.out). Only the first two rows are needed for T094.

## R90 (Rank). Short radii on the χ₃ shoulder

For the short support test of Stability S77–79, use the same compact stationary convex hypotheses, .50≤b≤b₊, and .785≤p=P/m≤p₊. In every essential dimension the inradius, hence also u pointwise, is strictly greater than R under the indicated bounds. In particular the first three rows apply for .630≤m≤τ₂₃ when P=j₃(m), and the fourth gives a variant with slightly larger p₊.

    p₊       b₊   R     10⁸(A₁,…,A₁₀)
    0.826794 0.62 1.8 50583934 24397684 76822641 -494923700 2093205566 -5434219767 8754386436 -8566347742 4662274252 -1083657399
    0.826794 0.632 1.76 48258906 22933066 58083021 -439291215 2085653688 -5844579124 9903027466 -10000000000 5537229236 -1295211622
    0.826794 0.64 1.7 44394767 18260506 63946957 -480670880 2200364082 -6012038001 10000000000 -9948969143 5439292841 -1257691327
    0.832    0.62 1.76 48244231 22557286 59959710 -397797130 1733038732 -4606312734 7557290939 -7499932658 4125459267 -966374789

Take exactly S77 with h(s)=0, hence no circumradius needed, and M₊,M₋ as there. For z positive use p₊, for z negative .785. In both triangles keep degrees (14,9) and (14,24) respectively, now using eight equal intervals in the first variable and knots 0,.60,.80,.93,1 in the second. The minimum coefficients over both triangles, both signs and both b endpoints exceed respectively .01501, .000821, .002377, .00992. The remaining scaling and geometric contradiction are exactly as in S77. This is a support assertion only.

