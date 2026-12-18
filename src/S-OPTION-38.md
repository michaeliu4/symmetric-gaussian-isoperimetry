# S-OPTION-38. A free skew field in the reciprocal moving frame

**Identity only.** Use the smooth compact stationary core and notation of V246, including position \(y\), \(p=a y\cdot\nu,\ \epsilon=a^2,\ B=b/a,\ X=a\Pi y,\ L=a^2(|y|^2-E|y|^2),\ D=|X|^2\), and
\[
 H_0=Ky-\nu/(ap),\quad P=aH_0,\quad
 Y=\Pi(\nabla H_0)X,\quad N=(\nabla H_0)^\top\nu,\quad
 U=W+B X/(2p^2).
\]
Here K is the original constant, possibly nonsymmetric matrix, and need not be changed. In particular if \(H_0\) is position-orthogonal it stays so. No sign on a scalar chart is claimed.

Set \(J=(K-K^\top)/2\). The two-column identities imply
\[
       \Pi P-Y-pN=2pJ\nu.                                          \tag{38.1}
\]
For any \(C^1\) function \(\phi(L,p)\) the expression
\[
 \boxed{\quad
 \left[p^2\phi_p W+
       \left(2\phi_L+\tfrac B2\phi_p-\phi/\epsilon\right)X\right]
       \cdot\frac{\Pi P-Y-pN}{2p}
 \quad}                                                           \tag{38.2}
\]
has integral zero. In fact \(J\nu\) is tangent, \(\nabla p=a p^2 U,\ \nabla L=2aX\), and
\(\operatorname{div}_\gamma(J\nu)=\operatorname{tr}JA-X\cdot J\nu/a=-X\cdot J\nu/a\).
Thus (38.2) is \(a^{-1}\operatorname{div}_\gamma(\phi J\nu)\). Identity (38.1) follows by \(Y=\Pi KX-pU,\ N=\Pi K^\top\nu+U\). In particular any function of \(p-1-BL/4\) cancels the first two terms of the X coefficient. Use one global function or a continuous piecewise smooth one (the integrated divergence has no jump cost in the continuous case); the two terms may not be optimized independently point by point.

There are also zero-cost affine moments separately. The rotational field \(F=\nu\cdot Jy\) satisfies \(E F=0\) by \(\operatorname{div}_\gamma(\Pi Jy)=bF\), and \((\mathscr L-1-q)F=0\) by rotational invariance of the Euler equation. Hence \(E p F=0\) since \((\mathscr L-1-q)p=ab-2p\). The divergence of \(L\Pi Jy\) gives \(b E L F=2a E p F\). Thus
\(E(1,p,L)X\cdot J\nu=0\) for \(b>0\). Also (zo.1) gives \(E p^2 W\otimes\nu=0\), hence
\[
 E p^2 W\cdot(N-U)=E pW\cdot(\Pi P-Y-pU)=0
\]
separately. These identities are valid without scalar stability. For the orthogonal regression \(K\) of V241 the rotational moment gives
\(\operatorname{skew}(aK\Sigma)=\operatorname{skew}E[(p-1)^2\nu y^\top/p]\) by expanding \(1/p=2-p+(p-1)^2/p\).

A complementary inequality prices the size of the skew column using only transverse derivatives. Let \(n\ge\|E\nu\nu^\top\|>0,\ 0\le c\le1\), and \(Y_\perp=Y-X(X\cdot Y)/D\). Then
\[
 E|\Pi\nabla H_0|^2
 \ \ge\ E\left[\frac{(X\cdot Y)^2}{D^2}+
       \frac{2c}{1+c}\frac{|Y_\perp|^2}{D}\right]
      +(1-c)(1/n-2)E\frac{|\Pi P-Y-pN|^2}{4p^2}.                \tag{38.3}
\]
Take the D quotients to be zero where \(D=0\). Indeed the skew part of \(\Pi\nabla H_0=\Pi K\Pi-A/(ap)\) is \(J_t=\Pi J\Pi\). Its symmetric part pays the entire longitudinal quotient and at least \(2|Y_\perp-J_t X|^2/D\) from the transverse row and column, while \(c|J_t|^2\) pays \(2c|J_t X|^2/D\). Completing the square gives the displayed transverse term. For the remaining part use \(E|J_t|^2=|J|^2-2E|J\nu|^2\) and \(E|J\nu|^2\le n|J|^2\). For \(n<1/2\), lowering c from 1 lets the original field pay directly for failure of the symmetric graph while retaining the entire radial derivative. This is a redistribution, not a gain to be added to the unchanged V246 full derivative.

None of these formulas licenses replacing K by its symmetric part in a position-orthogonal spectral argument. They keep the original K throughout.