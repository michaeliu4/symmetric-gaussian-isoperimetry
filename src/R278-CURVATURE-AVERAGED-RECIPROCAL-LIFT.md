# R278. A curvature-averaged reciprocal lift in dimensions 19 and 20

Under the standing hypotheses of R273 (ordinary even Gaussian stability, smooth closed centrally symmetric convex stationary boundary with \(H=u-b,\ 0<b\le.254\)), suppose \(u\ge u_0\) and \(\lambda_1(L)\ge\beta\) on odd functions for the nonnegative drift Laplacian \(L=-\mathscr D\). Then \(\lambda_{n+1}(L)>1+\sigma\) in these two rows:
\[
\begin{array}{c|rrr|rrrr}
d=n-1&u_0&\beta&\sigma&m=1-\sigma&D=d+3&\eta&C_*\\\hline
18&1.32&.865&.565&.435&21&.000915&33\\
19&1.20&.81 &.54 &.46 &22&.000235&34
\end{array}
\]
The first row applies at the 16/17 contact via B185 and the older R275. The second row needs only \(\|E\nu\nu^\top\|\le .28\) beyond the older 16/17 hypotheses. Neither claim is a contact exclusion.

## 1. Add a mean curvature budget

Keep R274's \(T=u^2+.6|X|^2\), \(h=\max(T,D/3)^{-1/2}\), \(k=\|A\|_{\rm op},\ q=|A|^2,\ X=Y-u\nu,\ t=|Y|^2\), and set
\[
 \mathcal B=qI-2A^2+(h^{-1}-b)A,\qquad
 \mathcal C=(q-b k)/2-1-\sigma/2-|\nabla\log u|^2 .
\]
Here T is local, unrelated to the integrated cubic moment. For any f in the odd spectral subspace through \(\lambda=1+\sigma\), we have
\[
                   E\mathcal C|\nabla f|^2\le0.                    \tag{278.1}
\]
Indeed \(\mathscr D\log u=1-q-b/u-|\nabla\log u|^2\); integrating against \(|\nabla f|^2\) and applying Young to \(2\nabla^2 f(\nabla\log u,\nabla f)\) gives
\(Eq|\nabla f|^2\le E(1+|\nabla\log u|^2)|\nabla f|^2+\frac12 E|\nabla^2 f|^2\).
By weighted Bochner with \(\operatorname{Ric}_\gamma=I-bA-A^2\), the final Hessian integral is at most \(E(\sigma+bk+q)|\nabla f|^2\). This proves (278.1). The point is to use a **positive** multiple of \(\mathcal C\) in the lower bound on the matrix being subtracted in R274: this helps precisely where the radial estimate degenerates, i.e. where curvature concentrates almost completely on one axis.

## 2. Pointwise comparison

Let \(\delta=.00017,\ \omega=2.2,\ A_0=2m/D+\eta,\ B_0=m/D^2\). We have
\[
 (m h^2-|\nabla h|^2+\delta\mathcal C)I+h^2\mathcal B
 \succeq [A_0-B_0T+\omega(h^2-1/D)^2]I.                          \tag{278.2}
\]
For \(T\le D/3\) use \(\mathcal B\succeq0\), \(q-bk\ge-b^2/4\), and
\(|\nabla\log u|^2=|AX/u|^2\le |X|^2\le T/.6\). The margin is at least
\[
 m/D-4\omega/D^2+(m/D^2)T-\eta-\delta(1+\sigma/2+.254^2/8+T/.6)>.00085
\]
by setting \(T=u_0^2\). For \(T>D/3\), write \(R=\sqrt T,\ r_*=R-b\),
\[
 K=(mT-\omega)(1-T/D)^2-(\eta+\delta(1+\sigma/2))T^2 .
\]
After multiplying by \(T^2\), the required sign is
\[
  K+T\lambda_{\min}(\mathcal B)-T^2|\nabla h|^2+
  \delta T^2[(q-bk)/2-|\nabla\log u|^2]\ge0.                    \tag{278.3}
\]
For \(T\ge58\) the comparison of R275 §2 gives \(T\lambda_{\min}\mathcal B\ge T^2|\nabla h|^2\): in the small-k case the upper bound there is \(.6+.92/d-.649636\,T/d<0\). Thus it suffices that
\(K-\delta T^3/.6-\delta(.254^2/8)T^2>0\), whose coefficients in powers of \(T-58\) exceed \(8,1.9,.069,.00066\), respectively.

For \(7\le T\le58\), use as in R274
\[
 T^2|\nabla h|^2\le (.6+.4u k)^2(1-u^2/T)/.6 .
\]
If \(2k>r_*\), concavity in the eigenvalues gives \(\lambda_{\min}\mathcal B\ge k(r_*-k)\), and \(k>.45R,\ r_*-k\ge R-u\). Also
\[
 (q-bk)/2\ge (R-b)(R-2b)/2-R(r_*-k).
\]
The sum \(T^2|\nabla h|^2+\delta T^2[|\nabla\log u|^2+R(r_*-k)]\) is bounded by \(Tk(r_*-k)\) times
\[
 \frac2{.6}(.8/7^2+.48/7+.16)+\delta\cdot58(2/(.6\cdot .45)+1/.45)<.912,
\]
using \(|X|^2\le2R(r_*-k)/.6\) and the large-k calculation in R274. Since \(T-.762\sqrt T\ge .90T-1.452\), it remains to check \(\mathcal H=K+\delta T^2(.90T-1.452)/2>0\).

If \(2k\le r_*\), use \(\mathcal B\succeq qI\) and set \(r=k/u\). By Cauchy \(q\ge(u-b)^2/d+u^2(r-1/d)_+^2\). Moreover
\[
 T^2|\nabla h|^2\le .6+.8u^2r+Tu^2r^2/15,\qquad
 |\nabla\log u|^2\le Tr^2/.6
\]
by \(u^2(1-u^2/T)\le T/4\). Drop the positive \(\delta T^2 q/2\). The remaining expression in (278.3) is at least
\[
 K-.6+Tu^2\left[\frac{(1-.254/u_0)^2}{d}+(r-1/d)_+^2-
 \left(\frac{.8}T+\frac{.127\delta T}{u_0}\right)r-
 \left(\frac1{15}+\frac{\delta T^2}{.6u_0^2}\right)r^2\right].
\]
With \(D_2=1-1/15-\delta T^2/(.6u_0^2)>0\), the bracket is minimized at \(r\ge1/d\) and its minimum is \(\mathcal Y/(u_0^2T^2D_2)\), where
\[
 \mathcal Y=\left[\frac{(u_0-.254)^2}d+\frac{u_0^2}{d^2}\right]T^2D_2-
 (u_0T/d+.4u_0+.0635\delta T^2)^2.
\]
It thus suffices that \(\mathcal Y>0,\ \mathcal P=(K-.6)T D_2+\mathcal Y>0\).

For clarity, the three one-variable signs just invoked are checkable by expansion on the two intervals \([a,c]=[7,20],[20,58]\): multiply each \(P((a+c z)/(1+z))\) by \((1+z)^j\) for \(P=\mathcal H,\mathcal Y,\mathcal P\) of degree \(j=3,4,6\). In both rows all resulting coefficients exceed .12 except for \(\mathcal P\) in the second row on \([20,58]\), where the constant, linear and quadratic coefficients exceed \(2,-1.8,180\) respectively (complete the square), and all later coefficients exceed .12. This proves (278.2).

## 3. Spectral consequence

Assume the gap fails. On the first \(n+1\) odd modes choose a unit f such that \(E(h\nabla f+f\nu/4)=0\). Set \(g=(\lambda-L)f,\ e=Efg,\ \rho=\lambda-\beta\). Ordinary stability, (278.1–2) and square completion give exactly (274.2) with the present \(A_0,B_0,\omega,D\). Use \(Etf^2<C_*\) by the compression of R273 §3, then the tangent at 5 in R274 §2, i.e. \(j=.0261>.254/(10-.254),\ \sigma_0=\sigma+\lambda j\). We obtain \(0\le F+c\sqrt e-w e\), where
\[
 \begin{aligned}
 F&=\sigma/16-\lambda A_0+B_0[\lambda(d+(d+25)j)+\sigma_0^2/.4],\\
 c&=B_0\sqrt{C_*(.065+\beta)\rho},\\
 w&=1/16-A_0+B_0[d+(4\sigma_0-\rho)/1.6]+\beta/D-\beta\rho/(4\omega).
 \end{aligned}
\]
In the first row \(F<-.0005308,\ c<.004572,\ w>.011357\); in the second \(F<-.0007221,\ c<.004430,\ w>.009074\). Both quadratic discriminants are negative, a contradiction.

## 4. Applicability on the 16/17 chord

At \(n=19\), use B185: \(N=E\nu\nu^\top\prec.220I,\ S=E|Y-\nu/a|^2<2.02744,\ a^2<.05892,\ u>1.32\). As \(N\preceq .73 E Y\nu^\top\) by S98zzt,
\(\Sigma=EYY^\top=I-N+bEY\nu^\top\succeq [1-(1-.25083/.73).220]I\succ .8555I\).
With \(P_-\) the first n odd modes and \(P_+=I-P_-\), view Y as the map \(v\mapsto v\cdot Y\). The exact identity \((L-I+ab)Y=-b(\nu-aY)\) and the **earlier** R275 give
\[
 \|P_+Y\|\le ab\sqrt S/(16/30+ab)<.1473 .
\]
Hence the square-map \(P_-Y\) has least singular value at least \(\sqrt{.8555-.1473^2}\). Testing \((L-I)Y=-b\nu\) against a unit first odd eigenfunction gives \(1-\lambda_1\le .25342\sqrt{.220}/\sqrt{.8555-.1473^2}<.131\).

At \(n=20\) the spectral floor .81 follows from R275. If \(\|N\|\le .28\), the width proof in R275 §1 at \(c=1.20,\ m_*=.0298,\ D_*=.534\) gives \(t_4>.844\), lower exponential estimate \(>1.494\), upper \(<1.486\) using \(e^{.72}<2.0545\). Thus the second row applies whenever this additional normal bound is known.
