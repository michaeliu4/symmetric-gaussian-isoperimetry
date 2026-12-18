# G161. Smaller prescribed-dimension threshold by splitting at pressure, not mass

Use G160 with the same \(\Delta_0=.0000944\). **Both** its prescribed conclusions hold already for every \(N\ge4{,}000{,}000\). This also bounds the ambient dimension required to witness a dimension-free strict deficit on the remaining arc by 159,998, without any hazard extremization (T133/V115 separately bound a suitably selected witness much more sharply).

Indeed let \(K=4{,}000{,}000\). At a larger-side mass \(m\ge1/2+\Delta_0,\ m<1\) take a finite attainer for the dimension-free profile, reduced to its effective rank n. This is available by G029; taking a.e. masses and then continuity suffices for the values.

* If \(b>.005\) then \(n+1\le4/b^2<160000\) by R27 when \(n\ge2\); rank one is harmless. This is the only case in which a strict deficit below the unrestricted chi envelope could occur.
* If \(0<b\le.005\), use **the pressure theorem itself** in G159 §4 and G150 §1, not a converse to the small-mass slope bound. These apply at any actual dimension-free attainer at this pressure: the half chord, ordinary stability and convex core are available, and \(C=\inf_j C_j(b)\), \(\gamma=b\) have the requisite normalization at every node. Thus a winning chi rank occurs. It can be chosen **strictly below** K, as follows.

In R6 notation with \(u=1/\sqrt{k},\ t=\sqrt\pi\Delta\), the continuous-rank minimum angle at \(k\ge4\) satisfies
\[
 \theta(u)< \sqrt\pi (F_k(\sqrt k)-1/2)+.31u^3
 \le u/3+.37u^3
\]
by the baseline formula \(\sqrt\pi(F_k(\sqrt k)-1/2)=Au(1/3+u^2h_0)\) with \(A\le1,\ h_0\le8/135\). At \(k=K-1\) this is less than .000166668, whereas \(t>.0001673\). At the continuous-rank minimum of \(K-1\) it beats K strictly by R6, and the positive-to-negative crossing propagates this to every larger mass. Decreasing successive crossings show that no rank \(\ge K\) minimizes at any such mass.

Thus \(I_N=I_\infty\) throughout the outer region for every \(N\ge K\). At the common endpoint \(1/2+\Delta_0\), G160 supplies equality to the unrestricted chi minimum. Since a winning rank is strictly below K, the proof of G150 §2 using R6 and B038 proves the exact restricted chi profile all the way to half for those N. In particular **any** remaining deficit below the prescribed-rank envelope in an ambient dimension \(\ge K\) would already imply a dimension-free deficit at the same mass. This is not an identification of the profile at all such masses.