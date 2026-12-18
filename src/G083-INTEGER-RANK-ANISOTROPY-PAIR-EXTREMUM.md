# G083. Integer-rank bound on the angular anisotropy

Geometry's G80 cold-read by the coordinator: the exact third derivative, unequal-pair comparison, and convex pressure interpolation hold under its stated conditions. T92 and G79 refer to [T093](T093-BALL-ARC-CONTACTS-RANKS-FIVE-TO-SEVEN-AT-0638.md) and [G082](G082-WEAK-ANGULAR-WITNESS-WITH-MEASURED-COVARIANCE.md). This is an extremal scalar inequality, not a new cost exclusion.

## G80. Integer-rank anisotropy via the second derivative on an unequal pair

This strengthens the trace loss in G79/T92 using the fact that the rank is an integer, not an arbitrary measure of eigenvalues. In the S-eigenframe let \(s_i=E x_i\nu_i\), \(m_i=E\nu_i^2\), \(\sum m_i=1\). Suppose \(s_i\ge\ell>0\), \(m_i\ge x_0>0\), e.g. by T92 with \(x_0\le F_{b_1}(\ell)\), for \(b\in[b_0,b_1]\subset(0,2)\). Define
\[
 c_b=4-b^2,\quad D_b(x)=4x-c_b x^2,\qquad
 s_b(x)=(bx+\sqrt{D_b(x)})/2,\qquad
 f_b(x)=s_b(x)^2-\lambda s_b(x).
\]
Fix \(0<\lambda<2\ell\) and a real \(U_0\). Assume at **both endpoints** \(b=b_0,b_1\), with \(c=c_b,\ A=2b-c\lambda,\ s_*=(1-(n-2)x_0)/2,\ e_*=2-cs_*\),
\[
 s_b(x_0)\ge\lambda/2,\quad b\ge\lambda/2,\quad
 4\max(A,0)/c<10\lambda e_* .
 \tag{80.1}
\]
Then writing \(a=\sum s_i^2-U^2/n\),
\[
 a\le (1-\delta)B_{b_0}+\delta B_{b_1}
 +U_0^2/n+(\lambda-2U_0/n)U-(U-U_0)^2/n,\qquad
 \delta=(b-b_0)/(b_1-b_0),
 \tag{80.2}
\]
\[
 B_b=\max_{0\le k<n,\ k\ \mathrm{integer}}\left[k f_b(x_0)+(n-k)f_b\left(\frac{1-kx_0}{n-k}\right)\right].
\]
At a single pressure take \(B_b\) itself. No extension of the radial or pressure hypotheses is implicit.

Indeed \(s_i^2\le m_i(1-m_i+bs_i)\) gives \(s_i\le s_b(m_i)\); since \(2s_i>\lambda\), \(\sum(s_i^2-\lambda s_i)\le\sum f_b(m_i)\). The function \(s_b(x)\) is concave in x and nondecreasing convex in b for \(x\in[0,1]\), so (80.1) ensures \(f_b(x)\) convex in b on the stated rectangle by monotone convex composition. It remains to maximize the sum at an endpoint pressure. Drop all other constraints except \(m_i\ge x_0,\sum m_i=1\); in particular no inverse-branch upper constraint on \(m_i\) is imposed.

Direct differentiation gives
\[
 f_b'''(x)=-6(Ax+2\lambda)D_b(x)^{-5/2}.
\]
In a pair of unequal free entries \(s-z,s+z>x_0\), we have \(s\le s_*<2/c\) and \(D_b(s+z)-D_b(s-z)=4(2-cs)z>0\). I claim \(f_b'''(s+z)>f_b'''(s-z)\) for every such z. If \(A\le0\), the numerator \(Ax+2\lambda\) at \(x=s-z<2/c\) is positive and the claim follows at once (also if the other numerator is nonpositive). If \(A>0\), (80.1) implies \(A D_b(s-z)<5(2-cs)(A(s-z)+2\lambda)\), since \(D_b\le4/c\). Hence
\[
 \frac{A(s+z)+2\lambda}{A(s-z)+2\lambda}
 <1+\frac{10(2-cs)z}{D_b(s-z)}
 \le\left(\frac{D_b(s+z)}{D_b(s-z)}\right)^{5/2},
\]
as claimed. Therefore \(F(z)=f_b(s-z)+f_b(s+z)\) has \(F'''(z)>0\), \(F'(0)=0\). An interior stationary point at positive z would have \(F''(z)>0\) by strict increase of \(F''\), and cannot maximize. Thus every free entry at a maximum is equal, giving the stated finite formula. This is a scalar extremal argument, not a graph or body enumeration.
