# G133. Explicit central arcs in dimension-free and prescribed profiles

**Dependencies.** This is a conditional assembly of G128, G130–132, G029, B038, B053, T120, R6, R27 and the V91/T124–129/V88 inputs used there. In particular **no classification theorem for projective minimizers** enters. Use probability-normalized Gaussian perimeter. Put \(m=1/2+\Delta\) (take complements for lower masses), \(j_n=\rho_n\circ F_n^{-1}\) for the chi profiles, \(c=1/\sqrt\pi\), and
\[
                 \Delta_0=10^{-103},\qquad N_0=10^{206}.
\]

1. For \(0<\Delta\le\Delta_0\),
\[
                   I_\infty(m)=\min_{n\ge1} j_n(m)
\]
and every finite-dimensional attainer is a centered ball in a winning rank times the free Gaussian directions, up to null sets and rotation. The value at half, \(c\), with no finite attainer, is B053.
2. For **every** prescribed integer \(N\ge N_0\) and \(0\le\Delta\le\Delta_0\),
\[
                   I_N(m)=\min_{1\le n\le N} j_n(m).
\]
The effective threshold is intentionally very large. This is a near-half fixed-profile result, not all masses or all dimensions.
3. For \(N\ge N_0\) and \(\Delta\ge\Delta_0\), \(m<1\), one has \(I_N(m)=I_\infty(m)\), **without** asserting that the latter is known throughout the intermediate open gap.

## Proof

At \(0<\Delta\le\Delta_0\), the G128 argument gives \(0<b\le820\Delta<10^{-100}\) for every variational pressure of a dimension-free winner. Indeed it proves the upper estimate a.e. throughout \(0<\Delta<9\cdot10^{-6}\); the right pressure at any interior point is at most the limit of those upper bounds from the right, by concavity and the supporting first variation. G029 and the rank-eight aperture of T120 give an actual finite-dimensional winner, with compact smooth convex essential core \(H=u-b\), rank \(d+1\ge8\). The same holds for any other attainer after removing free Gaussian directions. B053 and concavity give perimeter at least \(2c(1-m)\), as needed in T129 §4 and V88.

For \(j\ge1\) set \(R_j-d_j/R_j=b,\ d_j=j\), taking the positive root, and
\[
 C_j(b)=\rho_{j+1}(R_j)+b(F_{j+1}(R_j)-1/2),\qquad C=\inf_{j\ge1} C_j(b).
\]
These are pressure intercepts in boundary rank j. Differentiation shows \(C_j(b)=\max_{r\ge0}[\rho_{j+1}(r)+b(F_{j+1}(r)-1/2)]\). Comparing with the mode and using \(\rho_{j+1}(\sqrt j)>c\), tending to c by G122, gives \(|C-c|\le b/2\). In particular the G131 choice of positive weights \(C\pm b/2\) is admissible. At \(v_j=j^{-1/2}\) one has \(S(v_j)=\sqrt j/R_j\), and translation of radius in the single-factor integral of G131 yields
\[
 Z(S(v_j),v_j)=
 \frac{C-b(F_{j+1}(R_j)-1/2)}{\rho_{j+1}(R_j)}\le1 .
\]
This is an exact integer comparison; no continuous-rank approximation is used.

Writing \(P=I_\infty(m)\), one has \(P+b\Delta\le C\) because \(P\le j_{j+1}(m)\) for every j. Conversely, on the actual smooth compact convex core, the normal formula outside and nearest-foot upper bound inside, with the above weights, give
\[
  E Y\ \ge\ [(C+b/2)(1-m)+(C-b/2)m]/P=(C-b\Delta)/P\ge1.
\]
Thus G132 forces the core to be a centered sphere, proving point 1. Its pressure satisfies \(b\ge 3\Delta\) by T120; R27 gives \((d+2)b^2\le4\). Therefore every winning rank at \(\Delta_0\) is at most \(4/(9\Delta_0^2)<N_0\). More generally for \(\Delta\ge\Delta_0\), monotonicity of the pressure preserves \(b\ge3\Delta_0\), and G029 supplies a finite convex core at all such off-half masses. Rank one is already small; otherwise R27 bounds the essential rank as before. Padding into \(N\ge N_0\) proves point 3.

Now fix \(N\ge N_0\). R6 says the adjacent crossings decrease strictly and every rank occurs. At \(\Delta_0\) some winning rank is strictly below N, so
\[
          1/2<\tau_{N,N+1}<1/2+\Delta_0 .
\]
On \([\tau_{N,N+1},\,1/2+\Delta_0]\) the dimension-free winning rank can always be chosen at most N, giving point 2 there by padding. At the left endpoint the rank N ball itself ties, hence \(I_N=j_N\) there. By B038's ordinary width-to-hazard propagation, \(I_N=j_N\) at **every** more central mass down to half. R6 identifies this as the restricted-rank minimum. This proves point 2 including the closed endpoints. The argument uses the hazard principle for all prescribed competitors, not an assertion that an arbitrary full-rank minimizer remains stable in one more dimension.

The proof classifies dimension-free attainers on the punctured interval, and therefore prescribed attainers wherever their value equals that dimension-free value. For the remaining central fixed ball interval one may separately invoke the established smooth-interval and S099 half classification inputs; the value assertion itself does not require that step.

**Internal check.** The coordinator verified the pressure intercept, nodal identity, all-variational-pressure extension, finite rank cap, and B038 anchor. The intermediate mass interval remains open on the independent route.
