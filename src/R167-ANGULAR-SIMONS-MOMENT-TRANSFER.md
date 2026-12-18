# R167. A tangential Simons multiplier replaces a largest-curvature cap by a cubic moment cap

**Scope.** Use the G136 hypotheses and notation, but replace \(p=\max_i\kappa_i/s\le .10\) by the strictly weaker
\[
                    x=\operatorname{tr}(A/s)^3\le .10.
\]
No pointwise upper bound on \(s=|A|>0\) is assumed. In particular allow \(p\) up to \(\sqrt[3]{.1}\). The conclusion below is a spatial integral inequality; the accompanying scalar closure uses G137 and the V97 radial scale. No free Euclidean line is used. This does not exclude larger local cubic moments.

Let \(A\) denote the shape operator of a smooth compact centrally symmetric convex Gaussian stationary boundary with \(H=u-b,\ 0<b\le .065\); use ordinary even volume stability and the G136 multiplier bounds. Put \(\alpha=A/s\), write \(a_i\) for its eigenvalues, \(z=\operatorname{tr}\alpha^4,\ V=z-x^2\) and \(K=|\nabla A|^2-|\nabla s|^2\). Under weights \(a_i^2\) on the values \(a_i\), x and V are the mean and variance. In particular
\[
 p\le .465,\qquad z\le px\le .0465,\qquad V\le .0365.
\]
For G136's \(r=7/8,\ l=8/23,\ \delta=s^2-1+bsx,\ f=s-\sigma_x,\ P=s^{-1-r}M(x)+ls\), assume
\[
          .64\le M\le .66,\qquad |M'|\le .065 .
\]
These bounds follow from G136 §1, since \(M_i=\sigma_i^r(D_i-l\sigma_i^2)\le1.003-l\cdot.9935<.66\); all bracketing nodes are still admissible by \(1/\sqrt{\dim\Sigma}\le x\). The new spatial estimate is
\[
 E\left[\delta sP-(.98+s^2)f^2
        +.03673(5s^{1/8}+1.22s^3)V\right]\ \ge\ .001 E(K/s).           \tag{167.1}
\]

## 1. Why the angular fourth moment

Use \(\Phi(A)=\tfrac14\operatorname{tr}(A/s)^4\). This is homogeneous of degree zero. Its matrix gradient is \(s^{-1}(\alpha^3-z\alpha)\), orthogonal to A, so pairing Simons
\(\mathscr D A=(1-s^2)A-bA^2\)
with \(N(s)\nabla_A\Phi,\ N(s)=4.8s^{-r}+1.18s^2\), cancels the entire \(1-s^2\) term. Integrating by parts gives
\[
 E\, b s N(s)(\operatorname{tr}\alpha^5-xz)
 =
 E\big[N(s)\nabla_A^2\Phi(\nabla A,\nabla A)
                        +N'(s)\langle\nabla s,\nabla\Phi\rangle\big].       \tag{167.2}
\]
The first factor on the left is positive. The second is
\(\sum_i a_i^2(a_i-x)^2(a_i+x)\in[0,(p+x)V]\).
Thus the left hand side is bounded above by the last price in (167.1). The point of the power split in N is to buy both of G136's radial gradient terms without an uncontrolled coefficient depending on s.

The centering estimate G136 (136.4) remains valid verbatim: its derivation only needs \(K\ge|\nabla s|^2\) to integrate \(\mathscr D\log s\), and \(x\le.10\) in the expectation estimates. The former follows from the Codazzi estimate \(2(1-p^2)/(1+2p^2)>1\). Hence it suffices to show
\[
 E[\delta sP+b s N(s)(\operatorname{tr}\alpha^5-xz)-|\nabla f|^2]
                  \ge .015 E(K/s).                                     \tag{167.3}
\]
Integrate \(\mathscr D s=-s\delta+K/s\) against P and add (167.2). With
\(W_1=M s^{-2-r},\ W_2=l,\ W=W_1+W_2=P/s\)
the resulting integrand is
\[
 W[K-(1+r)|\nabla s|^2]+(P_x+2\sigma_x')\langle\nabla x,\nabla s\rangle
 -(\sigma_x')^2|\nabla x|^2+
 N\nabla_A^2\Phi(\nabla A,\nabla A)+N'\langle\nabla s,\nabla\Phi\rangle.
\]
Here \(P_s-1=-(1+r)W\). The interpolated M is Lipschitz and the differential of x vanishes a.e. on each nodal level as in G136.

## 2. A pointwise Codazzi inequality

Set \(\epsilon=.019\). Define the following parameters in the two blocks:
\[
\begin{array}{c|ccc}
 &C&\eta& e\\\hline
 1&4.8/M\in[7,8]&-7/8&.28\\
 2&1.18/l=1357/400&2&.13
\end{array}
\]
For each row and each \(|d|\le e\), the following holds pointwise:
\[
 \begin{split}
 (1-\epsilon)K-(1+r)|\nabla s|^2
 +\tfrac{2d}3 s\langle\nabla x,\nabla s\rangle
 +C\big[s^2\nabla_A^2\Phi(\nabla A,\nabla A)
                 +\eta s\langle\nabla s,\nabla\Phi\rangle\big]\ge0 .       \tag{167.4}
 \end{split}
\]
To see why this suffices, weight the two rows by \(W_1,W_2\), taking
\(d_1=\tfrac32 M'/M+3\sigma'_x/(sW),\ d_2=3\sigma'_x/(sW)\).
These obey the bounds since \(|\sigma'_x|\le.0325,\ sW>.82,\ s^2W>.98\); the two minima follow by differentiating \(.64s^{j-2-r}+ls^j\), \(j=1,2\). The remaining price
\[
 (\sigma_x')^2|\nabla x|^2\le .00035 K/s^2
\]
uses \(s|\nabla x|\le3\sqrt{V K}\). Finally
\(\epsilon W\ge .015/s+.00035/s^2\), since \(.015/.82+.00035/.98<.019\), proving (167.3).

## 3. Proof of (167.4)

It suffices to check the endpoints of C since (167.4) is affine in C. Work at a diagonal point and regard \(\nabla A\) as a fully symmetric three-tensor. The triple-distinct entries are harmless: their divided-difference coefficient for the pair of matrix indices j,k is at least \(1-\epsilon-Cz>0\), since that from \(s^2\nabla_A^2\Phi\) is \(a_j^2+a_ja_k+a_k^2-z\).

Fix a singleton index i for all entries of type \((i,j,j)\), including \((i,i,i)\). Write
\[
 t=a_i,\quad v_j=\nabla_i A_{jj},\quad u=\sum a_j v_j,\quad D_j=v_j-u a_j.
\]
Then \(\sum a_jD_j=0\), and in this block
\[
 K=\sum D_j^2+2\sum_{j\ne i}v_j^2,\quad
 s\nabla_i x=3\sum a_j^2D_j,\quad s\nabla_i\Phi=\sum a_j^3D_j.
\]
The contribution to the Hessian term multiplied by \(s^2\) is
\[
 \sum_j(3a_j^2-z)D_j^2-2u\sum_j a_j^3D_j
           +2\sum_{j\ne i}(t^2+ta_j+a_j^2-z)v_j^2 .
\]
Indeed the first two terms follow by differentiating the normalization \(A/|A|\) twice along the diagonal perturbation; each off-diagonal divided difference occurs twice by symmetry. This last contribution is essential to overcome the Kato loss.

The following scalar estimates prove nonnegativity by completing squares. Set \(z_*=.0465,\ h=x-t^3\in[0,.10-t^3]\),
\[
\begin{split}
 L&=1-r-2t^2-2\epsilon(1-t^2)+2Ct^2(1-t^2)^2,\\
 Q&=3(1-\epsilon)+C(2t^2-3z_*),\qquad J=4t^2Q,\\
 B&=t[2(1-\epsilon)+C((3-\eta/2)t^2-2t^4)+et],\\
 D&=(1-\epsilon+C(3t^2-z_*))(1-t^2)+Jt^2,\\
 E(y)&=Q-J+C(5y^2+2ty),\qquad R(y)=C[(1+\eta/2)y+2t]+e .
\end{split}
\]
Here \(Q,D,E(y)>0\) for \(0\le t,y\le.465\). In the expansion of (167.4) the coefficient on \(u^2\) is at least \(L+2Cth\), using \(z\ge t^4\). In the linear part use \(\sum_{j\ne i}a_j D_j=-tD_i\) for the common term \(2C(t^2-z)\) in the coefficient of \(2u\sum_{j\ne i}a_jD_j\). The absolute coefficients on \(2uD_i,2uD_j\) are then at most \(B,a_j^2 R(a_j)\), respectively. In detail the i coefficient is
\(-t[2(1-\epsilon)+C((3-\eta/2)t^2-2z)-dt]\), whose square bracket is positive. The j coefficients equal \(a_j^2[C((1+\eta/2)a_j+2t)+d]\).
For the diagonal terms reserve \(J\sum_{j\ne i}D_j^2\ge Jt^2D_i^2/(1-t^2)\) and use \(z\le z_*\). This leaves coefficients at least \(D/(1-t^2)\) for i and \(E(a_j)\) for each other j.

Thus after completing squares it suffices that
\[
 L-\frac{B^2(1-t^2)}D+
 h\left[2Ct-\sup_{0\le y\le.465}\frac{y R(y)^2}{E(y)}\right]\ge0 ,
\]
using \(\sum_{j\ne i}a_j^3=h\). By affinity in h it suffices to check its endpoints. The resulting two polynomials
\[
 P_0=LD-B^2(1-t^2),\qquad
 P_1=[P_0+2Ct(.1-t^3)D]E(y)-D(.1-t^3)yR(y)^2
\]
are strictly positive throughout the indicated square. For transparency the following are lower bounds on their ordinary Bernstein coefficients of degrees 12 and \((16,3)\) **on the whole interval and square**, respectively:
\[
 \begin{array}{c|cc}
 (C,\eta,e)&P_0&P_1\\\hline
 (7,-7/8,.28)&.057&.088\\
 (8,-7/8,.28)&.052&.096\\
 (1357/400,2,.13)&.046&.021
 \end{array}
\]
To reproduce, replace \(t^m y^n\) by
\(.465^{m+n}\binom{i}{m}\binom{j}{n}/[\binom{16}m\binom3n]\)
in entry \((i,j)\), and analogously in degree 12. This is a fixed low-degree polynomial sign, not a search over curvature patterns or dimensions. It proves (167.4) and completes (167.1).

**Application.** If the scalar price in G137 gives
\(4(1-Y)\ge\delta sP-(.98+s^2) f^2+.03673(5s^{1/8}+1.22s^3)V\)
with the same G136 multiplier, then (167.1) yields \(E Y\le1\), excluding a strict T133 knot chamber under the sole additional pointwise restriction \(x\le.10\). Equality forces \(K=0\), hence \(\nabla s=0,\nabla A=0\); a connected compact case must be a round centered sphere by the standard parallel-shape classification (or use the farthest point and Codazzi as in G135). This statement alone does not give a global moment bound.

**Internal check.** Geometry and the coordinator independently cold-passed the spatial estimate, including the singleton-block Hessian transfer and its uniform Bernstein coefficients.
