# G129. The sole remaining sign for large prescribed ambient in the G128 window

Take a prescribed minimizer in \(N\ge60000\), \(m=1/2+\Delta\), \(0\le\Delta\le10^{-5}/\sqrt{N-1}\), orienting by the larger side (or choosing the negative multiplier at half). In the notation \(u=x\cdot\nu,\ U=E u,\ H-u=-b\), B038 and G128 give
\[
                      0<b_N(1/2)\le b<.06217 .                    \tag{129.1}
\]
This works for every minimizer, not just a differentiability parameter. If \(U>0\), it is the centered full-rank ball. If this conclusion fails, then necessarily
\[
       U<0,\qquad T=E x\nu^\top\ \text{is invertible and indefinite},
\]
and neither side is convex. Thus every minimizer with a spare Gaussian line is ruled out. We use G127 and the ordinary regularity/cutoff inputs of S2/S6/S7, not a stability assertion in a padded dimension. For \(m<1/2\) use the complement.

## 1. Rank pruning

A variational multiplier survives every genuine factorization by free axes. Indeed the factor is minimizing in its ambient rank (lift an improvement), and a compactly supported deformation of its regular part can be lifted with a fixed nonnegative even cutoff of positive integral in the unused directions; the two first variations acquire the same factor. Hence in its effective rank \(n\ge3\), with \(d=n-1\), B038 again gives
\[
 b\ge b_n(1/2)>\frac1{3\sqrt{d+1/3}},
\]
and \(d\ge29\). Ranks one and two are impossible by the established rank-three half result, since \(I_n(1/2+\Delta)\ge I_3(1/2+\Delta)\ge(1-2\Delta)I_3(1/2)>.57\), whereas the ambient median ball competitor gives \(P<.5642\). Here \(I_3(1/2)=\rho_3(\operatorname{med}\chi_3)>.571\), e.g. by the mode telescope and median bounds of G122.

The centered dilation \(Q(u)\) when \(U=0\) would give \(-2E u^2\ge0\), by \(L u=2u-b\), impossible since \(b\ne0\): \(u\equiv0\) makes the radial field tangent on the regular boundary, so its local scaling changes the nonzero constant curvature \(H=-b\), a contradiction. If there is a spare line with coordinate z, the even centered product test \(u(z^2-1)\) in the *original* ambient dimension gives \(2bU\ge0\), so \(U>0\). These are the usual finite-energy S6 cutoff tests (truncate the line factor in Gaussian \(H^1\), subtract its mean or use a compact smooth correcting bump).

## 2. The favorable sign

If \(U>0\), S6 gives convexity and smooth compact convex quotient after removing lineality. Only \(29\le d\le77\) needs consideration before G127. For this range put \(x=b\sqrt d\in[.331,.546]\); the same first estimate of G128 §2, now with the G122 ambient competitor rather than \(P\le c\), gives
\[
 .178 < .640x-.307x^2 \le 4d[1-(c-1.5b\Delta)/P]
 \le 4d\!\left[\frac{.05570}{N-1}+\frac{1.5 b\Delta}{c}\right]<.00030 .
\]
The left strict constant follows from the endpoints; the contradiction excludes the range. For \(d\ge78\), G127 applies since \(\Delta\le10^{-5}/\sqrt d\), so the quotient is round and \(n=N\).

## 3. The other sign cannot be a convex complement

A convex larger side has \(U>0\). If its complement is convex, orient that side outward; now \(H-u=b>0\). After removing lineality, the centrally symmetric convex essential body with interior is bounded and smooth by the usual convex regularity input; indeed opposite recession vectors produce lineality. Here \(H=u+b>0\). On this compact boundary put \(B=A/H\). The Simons and trace equations give
\[
  (\mathscr D+2\nabla\log H\cdot\nabla)B
       =bH(B^2-\operatorname{tr}(B^2)B).
\]
Pair with B under \(H^2\)-weighted Gaussian surface measure. Since \(B\ge0,\ \operatorname{tr} B=1\), the pointwise quantity \(\operatorname{tr} B^3-(\operatorname{tr} B^2)^2\) is nonnegative. The left integral is \(-E H^2|\nabla B|^2\), so B is parallel and all its positive eigenvalues agree. At a farthest point the tangent circumsphere gives \(A\ge I/|x|\); hence \(B=I/d\) everywhere by connectedness. Codazzi gives constant H, so this is a centered sphere.

But its radius must be below \(\sqrt d\), impossible for side mass \(1/2-\Delta\). In fact
\[
 \tfrac12-F_n(\sqrt d)
 \ge(\operatorname{med}\chi_n-\sqrt d)\rho_n(\operatorname{med}\chi_n)
 > .05/\sqrt d
\]
by the same \(d+1/3\) median-square bound and \(\rho_n(\operatorname{med}\chi_n)>.55\) for \(d\ge29\) (use the mode lower bound \(c\) and loss \(\le(1/3+2/[9(d+1)])^2/(4d)\)). This proves the claim. Finally S2 identifies \(\ker T\) with free directions, and S7 after reversing sign rules out the semidefinite case for \(U<0\), since it would again be a convex complement. This argument does not exclude a full-rank indefinite nonconvex winner.

**Review.** Rank and the coordinator checked the ambient-to-essential transfer, rank pruning, cutoff identities, and exclusion of convex complements. The only geometric residual stated here is full-rank indefinite and nonconvex; its existence is not asserted.
