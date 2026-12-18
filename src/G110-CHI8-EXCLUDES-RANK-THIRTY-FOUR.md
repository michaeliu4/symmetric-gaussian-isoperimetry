# G110. Rank 34 on the prospective eighth phase

Assume G108 (including free-line stability and the corresponding case of a nonround tie). Use the exact G108 procedure with G109's sensitivity allowance, \(R=39.4\) from R121, \(h\) from R129c, and \(C_*\) from R123/R123a as in G108. These seven rows exclude rank 34.

    b left    b right   h     C*
    .29739    .30000   2.71  2.060
    .30000    .30500   2.67  2.094
    .30500    .31000   2.63  2.094
    .31000    .31500   2.60  2.123
    .31500    .32000   2.56  2.123
    .32000    .33000   2.48  2.084
    .33000    .33807   2.41  2.063

The six absolute power sums with their s derivatives are below \((550,1.59,.28,4.28,.062,.036)\), and only \(\theta\) needs the G109 relaxation. In geometry-G110.py and .out, spectral minimum \(>1.81\cdot10^{-6}\), feasibility slack \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018B_i(J)\), normalized angular minimum \(>10^{-5}\), depth at most five. The far tails use exactly G108's half-unit cells, not the unsuccessful enlargement of the work-in-progress note. This remains a restricted result using exact scalar verification.

**Internal review.** The coordinator checked the exact pressure partition, both sources of curvature caps, all support floors and the sensitivity allowance, then replayed all seven sign rows bit for bit using independent row-split processes. This does not exclude other ranks.
