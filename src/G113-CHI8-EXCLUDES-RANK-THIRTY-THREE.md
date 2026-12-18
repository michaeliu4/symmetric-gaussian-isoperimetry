# G113. Rank 33 on the prospective eighth phase

Under the assumptions of G108 including free-line stability and the nonround lower-knot case, the following seven rows exclude effective rank 33. The radius cap is 38.7 from R121, h from R129c, and the curvature ceilings from R123 and R123a as in G108.

    b left    b right    h     C*      method
    .29832    .30000    2.71  2.058    A
    .30000    .30500    2.67  2.092    A
    .30500    .31000    2.63  2.092    B
    .31000    .31500    2.60  2.126    B
    .31500    .32000    2.56  2.126    B
    .32000    .33000    2.48  2.102    A
    .33000    .34300    2.37  2.072    A

A is exactly G108. B substitutes (111.2) in that procedure, taking the row's \(U_*\) for G111's mean support bound \(R\); it does not use G112. In both methods the six absolute power sums with their s derivatives are bounded by \((597,1.46,.24,5.56,.083,.050)\). The G108 data bounds hold except for \(|c_L|<.046\) instead of .04. This does not change the conclusion: with \(2.37\le u\le r\le38.7,\ |c_W|<.668,\ |\alpha|<.523\),
\[
 |\partial_L\phi_r|\le (.668+|33-t|\cdot.046)/r<3,\qquad
 |\partial_L\mathcal D|/u\le .046+.523(1+.4t/u)/33<5 .
\]
The former coarse budgets for \(\phi,\mathcal D\) still hold (the L term in \(\phi\) is below .2). No sign is inferred from approximating a reciprocal by its tangent.

Companions geometry-G113A.py, geometry-G113B.py and respective .out files: spectral signs \(>1.81\cdot10^{-6}\), C-feasibility slack \(>9\cdot10^{-9}\), \(B_i(Jv)>.000018 B_i(J)\), normalized angular signs \(>10^{-5}\), depth at most five. These are exact auxiliary calculations, not a computer-free proof.

**Independent replay.** The coordinator matched all seven pressure sections and exact table inputs, checked the G111 substitution in the three designated rows and the scalar sensitivity range, and reproduced the author outputs bit for bit in separate processes. This excludes only effective rank 33 in the scope stated above.
