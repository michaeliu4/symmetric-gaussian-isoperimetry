# V82B. Eighth-branch exclusion in ranks 22–25

Under exactly V81's hypotheses (G101 dimension-free last contact, or corresponding nonround endpoint contact, in G107's branch; compact smooth centrally symmetric convex essential core; ordinary even stability and stability after padding by a free line), no contact can have rank \(22\le n\le25\). The padded stability is not implied by fixed-ambient stationarity. This is a conditional rank exclusion, not a standalone proof of the full profile.

Use V81 with precisely the same geometric comparison (V67, V69, V71 and G105), mass correction, signed drift, three \(K\)-vertices, endpoint-chord losses, and directed interpolation. In particular \(P=j_8(m)\), \(\tau_{89}\le m\le\tau_{78}\), \(H=u-b\), \(0<b\le b_8(m)\), \(m_0=.56917072,\ p_0=.55163529,\ P\le p_0-.36251478\omega-1.5\omega^2\) with \(\omega=m-m_0\in[\max(0,.29(b_0-.36251480)),.005124]\). The normalized scalar check again subtracts \(10^{-6}\) before interpolation. The following are the successive pressure endpoints and maximum radius by R121:

    n   endpoints                                                            radius
    22  .31247 .32 .325 .33 .3325 .335 .34 .345 .35 .36 .37 .38                 30.3
    23  .31078 .32 .325 .33 .3325 .335 .34 .345 .35 .36 .37 .38                 31.2
    24  .30920 .32 .325 .3275 .33 .3325 .335 .34 .345 .35 .36 .37 .38           32.0
    25  .30771 .315 .32 .3225 .32375 .325 .3275 .33 .335 .34 .345 .35 .36 .37 .38 32.8

In each witness the fourth coordinate is h and sixth is \(C_*\ge3-Eq\). Use R122 for h up to .320 (2.54), .370 (2.13) and .380 (2.05), with R129b on \(.307\le b\) and \(L_{\rm pole}\le32.8\) giving 2.59,2.55,2.52,2.48,2.44,2.40,2.37,2.33,2.29,2.25 through .315 to .360 in steps of .005. Use R129d on \(.320\le b\le .330\) for 2.565,2.546,2.519,2.508 through .3225,.325,.3275,.330, respectively; .32375 uses the .325 bound. R129d uses \(q\ge(2.44-.335)^2/24>.17\) from R129b. Any smaller h also applies.

For \(C_*\) use the **lower** pressure R123a cap on the last one, two, two, and three strips of ranks 22,23,24,25 respectively. On the other 40 strips use the **upper** pressure R130 fourth column in units \(10^{-4}\), rounding the upper endpoint .32375 up to .325 there as well. No pressure-dependent improvement in U is needed. The R130 replacement is the mean-curvature exterior tangent estimate, not an extrapolation of R123.

**Analytic transfer.** V82B.py (22), V82R23.py, V82R24.py and V82R25.py carry the exact witnesses in V81's order and units. The degree-16 price and degree-(96,8) field arithmetic is unchanged. Apply G107's \(10^{-17}\) bounds on \(L,T=1-F_n\), including the far tail \(r\ge14.5\). The constants for sensitivity in this enlarged range can be checked as follows. In V81 notation,
\[
 |c_W|<.59,\quad |c_L|<.03,\quad |\alpha|<.5,\quad |c_*|<.64,\quad
 \lambda/(\lambda-1)<1.32,\qquad \max_i |p_i|10^{-14}\le4 .
\]
V81's absolute sums on intervals of length .25 starting at 2, up to 33, give the independent polynomial parts of \((\phi,\Psi,\psi)\) omitting L,W bounded by \((114,.64,.09)\), their derivatives by \((19,.15,.19)\); the \(w=r-u\) coefficient parts by \((2.55,.048,.030)\), derivatives \((4.2,.091,.066)\). Thus for \(2\le u\le r\le33\) use \(|\psi|<1.1,\ |\psi_r|<2.41,\ |\psi_u|<.03,\ |\phi_r+rKH\phi_u|<3200\) (allow \(L<5,\ |W|\le1\)). Hence
\[
 |\mathcal D|/u<24\cdot10^6,\quad
 |\partial_T\mathcal D|\le u(|c_W|+|\alpha|)<37,\quad
 |\partial_L\mathcal D|\le u(|c_L|+|\alpha|/n)+|\alpha|\zeta t/n<12,\quad
 |\partial_{L,T}\phi_r|<17 .
\]
For example the last contribution to the bound for \(|\mathcal D|/u\) is at most
\(545[66\cdot1.1+1089(2.41+1090\cdot.03)]\); \(\mathcal G\) on the secondary gradient is independent of L and T. With \(|v|,|v'|,|v''|<2\cdot10^4\) directly from the degree-5 absolute sums, both complete partial derivatives are \(<3\cdot10^{10}\) as in V81. This fits the \(10^{-6}\) reserve.

**Author replay.** V82B.out combines the 48 rows in rank-then-pressure order. Spectral minimum \(>1.842\cdot10^{-6}\), feasibility slack \(>9.9\cdot10^{-9}\), normalized v \(>.000018\), normalized final signs \(>.000010015\), maximum depth six. The first displayed minimum in the radial triple is an unrestricted signed field. This step uses substantial exact rational computation; it is not a computation-free derivation of the conjecture.

**Independent replay.** The coordinator matched the pressure ranges, R129b/d short-support floors, all 48 sources of curvature caps (40 pressure-upper R130, eight pressure-lower R123a), and the analytic transfer shape bounds. All 48 complete scalar sign outputs matched bit for bit when run in separate exact arithmetic processes. This excludes only ranks 22–25 as specified. The new phases are not inferred at any further rank.
