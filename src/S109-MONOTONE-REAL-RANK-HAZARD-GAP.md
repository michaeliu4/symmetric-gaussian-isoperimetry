# S109. Exact monotonicity of the exterior-hazard gap across two real ranks

For real ranks \(n>k\ge2\) and pressure \(b\ge0\), define
\[
 R_j=R_j(b)>0,\qquad R_j-(j-1)/R_j=b,\qquad
 L_j(b)=\frac{1-F_j(R_j)}{\rho_j(R_j)}
       =\int_0^\infty e^{-R_j t-t^2/2}(1+t/R_j)^{j-1}\,dt.
\]
Then **\(L_k(b)-L_n(b)\) is positive and strictly decreasing in b**. This is a scalar profile fact, with no assumption on minimizers.

Proof. Fix \(b>0\); regard \(Q=(j-1)/R_j^2=1-b/R_j\) as the rank parameter and put \(r=b/(1-Q)\). As j increases, Q increases, and
\[
 L=\int K(t)\,dt,\quad
 K(t)=\exp\left[-bt-t^2/2-\int_0^t\frac{Qv}{1+v/r}\,dv\right].
\]
All integrals below run from 0 to infinity. The kernel decreases with Q, giving \(L_k>L_n\) (at b=0 the same holds by varying r in the kernel directly). Write \(M_i=\int t^i K\) and \(N_i=\int t^i K/(1+t/r)\). Then
\[
 \begin{split}
 -b\,\partial_Q L
 &=\int K(t)\int_0^t \left[\frac{bv}{1+v/r}+\frac{Qv^2}{(1+v/r)^2}\right]dv\,dt\\
 &\le bM_2/2+QM_3/3
   =M_1-(1/2-Q/3)M_3-QN_3/2 ,
 \end{split}
\]
where \(-K'/K=b+t+Qt/(1+t/r)\) and we integrated \((t^2K)'\). Also
\[
 \frac{1-bL}{1+Q}=\frac{M_1+QN_1}{1+Q}
                 =M_1-\frac{QN_2}{r(1+Q)} .
\]
We claim \(-b\,\partial_Q L<(1-bL)/(1+Q)\). Since \(M_3\ge N_3\), it suffices that
\[
 \frac{N_3}{N_2}>\frac{6Q}{(1+Q)(3+Q)r}.
\]
The right side is at most \(3/(4r)\) since \(0\le Q\le1\). For the tilted kernel \(K/(1+t/r)\), its negative log derivative is at most \(b+1/r+2t\). Integration by parts gives \(2N_1\le(b+1/r)N_2+2N_3\), so by Cauchy \(z=N_3/N_2\) satisfies \(2/z\le b+1/r+2z\le r+2z\). This implies \(z>3/(4r)\): indeed at \(3/(4r)\) the reverse strict inequality holds as \(r^2\ge j-1\ge1\). The claim follows.

Thus \((1-bL)/(1+Q)\) strictly decreases with rank at fixed b. But its negative is exactly \(dL_j/db\) at fixed rank, by the chi derivative and \(R_j'=1/(1+Q)\). This proves the monotonicity, extended to b=0 by continuity.

**Application to a sharp contact.** Write \(H_j(m)=j_j(m)/(1-m)\) for the chi hazard (here \(j_j\) denotes the rank-j perimeter curve) and \(b_j(m)=-j_j'(m)\). If \(m\ge m_0\) with \(b_*=b_k(m_0)>0\) and \(0\le b\le b_k(m)\), then
\[
 H_k(m)^{-1}-L_n(b)\le
 L_k(\max\{b,b_*\})-L_n(b)\le L_k(b_*)-L_n(b_*).
\]
The second inequality uses S93 for \(b\ge b_*\) and strict decrease of \(L_n\) for \(b\le b_*\). At a compact smooth convex contact \(P=j_k(m)\) use S10's exterior Jensen inequality with \(U=Eu,\ \bar q=E|A|^2,\ D=(1-\bar q)/b\), \(b>0\). For \(R=R_n(b),\ Q=(n-1)/R^2\) one obtains
\[
 c_q b(D-1/R)+c_H(R-U)\le L_k(\max\{b,b_*\})-L_n(b)
\]
where \(K\) is the above rank-n kernel and
\[
 c_q=\int K(t)\int_0^t\frac{v}{(1+v/R)^2}\,dv\,dt,\quad
 c_H=\int K(t)\int_0^t\frac{(v/R)^2}{(1+v/R)^2}\,dv\,dt.
\]
Indeed the S10 lower integrand is
\(\exp[-bt-t^2/2-\int_0^t v qh/(h+vq)\,dv]\) at \(q=\bar q,\ h=U-b\).
It is jointly convex decreasing in \(q,h\), by concavity of the parallel sum. Its tangent at \(Q,R-b\) gives the bound since \(Q-\bar q=b(D-1/R)\). Both losses are nonnegative by stability and Gaussian dilation \(D\ge1/U,\ U\le R\). Jensen lower estimates for the inner integrals are \(t^2/[2(1+2t/(3R))^2]\) and \(t^3/[3R^2(1+3t/(4R))^2]\), respectively. No angular pressure certificate or unrestricted conclusion is assumed here.

**Internal check:** the coordinator independently verified differentiation at fixed pressure, the moment integration-by-parts inequality, the strict positive-rank comparison, and the two-variable tangent remainder. This is an analytic input for the new [rank-seven contact aperture](G101-CHI7-PROSPECTIVE-CONTACT-AND-PRESSURE-APERTURE.md), not a new contact exclusion.
