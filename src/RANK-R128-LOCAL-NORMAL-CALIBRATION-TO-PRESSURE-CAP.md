# R128. An exact local normal calibration up to the ordinary pressure cap

**Result.** Fix integer \(j\ge2\) and \(0<b<2/\sqrt{j+2}\), and let
\[
 R-j/R=b,\quad \Delta=bR=R^2-j\in(0,2),\quad
 C_j=\rho_{j+1}(R)+b(F_{j+1}(R)-1/2).
\]
For every \(d\ge j\) consider a compact smooth oriented Gaussian stationary boundary in \(\mathbb R^{d+1}\), with \(H=u-b\) and normalized Gaussian surface law E. Its outer shape operator A may have either sign. Put
\[
 D_j(A)=\min_{\Pi}\|A-R^{-1}\Pi\|_F,
\]
the minimum over orthogonal projections of rank j on each tangent space. There are \(\epsilon,c>0\), depending only on \(j,b\), such that if \(D_j(A)\le\epsilon\) everywhere, then
\[
 P+b(\gamma(K)-1/2)\ \ge\
       C_j+c P E\,[D_j(A)^2+|\nabla A|^2].                  \tag{128.1}
\]
One can take uniform constants on any compact subinterval of the indicated pressure interval. No stability, convexity, global rank alignment, or graph assumption is used. The scalar argument is independent of ambient rank. The reference is the **actual** j-node even if it does not minimize the discrete costs. The threshold \(2/\sqrt{j+2}\) is exactly the usual ordinary stability cutoff for the active ambient rank \(j+1\). The conclusion is local in the spectrum; no global approach to any node is assumed known.

**Normal cost.** Set \(\psi(t)=(1+t)_+e^{-t}\) and
\[
 Y(A)=\int_{\mathbb R}(C_j+(b/2)\operatorname{sgn}t)
           e^{-bt-t^2/2}\prod_i\psi(t\kappa_i)\,dt .
\]
Both weights are positive: \(\rho_{j+1}'(z)=(j/z-z)\rho_{j+1}(z)\) gives \(\rho_{j+1}(R)>b(1-F_{j+1}(R))\). The nearest-foot formula gives \(P+b(\gamma(K)-1/2)\ge C_j+P(1-EY)\).

At the node, shifting to \(z=R+t\) makes the integrating law a probability measure
\[
 d\mu(z)=\rho_{j+1}(z)
  \frac{C_j+(b/2)\operatorname{sgn}(z-R)}{\rho_{j+1}(R)}\,dz,\qquad z>0 .
\]
Write brackets for its expectation. Introduce
\[
 e=R\langle z^{-1}\rangle-1,\qquad J=1-4(j-1)e,\qquad M=R^2.
\]
Two small but decisive strict inequalities are
\[
                          \frac1{4j}<e<\frac1{4(j-1)}.         \tag{128.2}
\]
Indeed the jump gives \(\langle f'+(j/z-z)f\rangle=-b f(R)\). Set \(w=4je\). Thus
\[
 \langle z\rangle=R+w/(4R),\qquad
 \langle z^{k+2}\rangle=(j+1+k)\langle z^k\rangle+bR^{k+1}
 \quad(k\ge0).
\]
The even moments are independent of w and all odd moments increase strictly in w. First,
\(\langle t^4\rangle=1+(M+j+2)(1-w)>0\), giving the upper bound. For the lower bound use the positive moment \(\langle z(z-R)^4(z-2R)^2\rangle\), increasing in w because every odd-power coefficient is positive. Its value at the *formal* substitution \(w=1\), multiplied by \(4R\), is
\[
           -6M^2+(-36-4\Delta+5\Delta^2)M+
                              (6-\Delta)(4-\Delta)(2-\Delta)<0 .
\]
Here \(M\ge2\), the middle coefficient is at most \(-24\), and the last term at most 48. To reproduce the polynomial, the central moments \(m_k=\langle t^k\rangle\) satisfy \(m_{k+2}=-2Rm_{k+1}+(k+1-\Delta)m_k+kR m_{k-1}\) for \(k\ge1\). At \(w=1\), \(m_2=1/2,\ m_3=(2-\Delta)/(4R),\ m_4=1\); use \(m_7-Rm_6-Mm_5+R^3m_4\).

**The two jets.** In the separated spectral neighborhood write \(a\) for the mean of the j active eigenvalues \(\lambda_i\) near \(1/R\),
\(\sigma^2=\sum_{i=1}^j(\lambda_i-a)^2\), and \(p=\sum_{\rm inactive}\kappa_i^2\).
Then \(D_j^2=j(a-1/R)^2+\sigma^2+p\). The scalar derivative in a means varying all active principal values together, keeping the others zero. At \(A_*=R^{-1}\Pi\), with \(Y(A_*)=1\), the first two derivatives and the other quadratic coefficients of Y are
\[
 Y_a=-j\langle t^2/z\rangle,\qquad
 Y_{aa}= j\langle(j t^4-M t^2)/z^2\rangle,\qquad
 [\sigma^2]Y=-\tfrac M2\langle t^2/z^2\rangle,\qquad
 [p]Y=-\tfrac12\langle t^2\rangle.                           \tag{128.3}
\]
These follow by differentiating the active product and expanding the inactive factors. The active cutoff changes over an interval of length \(O(D_j)\) around \(t=-R\), where the product of the j active linear factors is \(O(D_j^j)\), so the resulting integral error is \(O(D_j^{j+1})\). Use the uncut active product on \(t>-R\) for Taylor expansion. The inactive product there equals \(1-pt^2/2+O((|t|^3+t^4)D_j^3)\) on \(|t|D_j\le1/2\) by expanding the logarithm (or bounding the exponential remainder for a nonpositive exponent); elsewhere the integrated tail is negligible by Gaussian decay and the bound by one for the inactive factors. These errors are uniform in d.

For a fiber potential use
\[
    F=f(a)+\tfrac B2\sigma^2+\tfrac G2p ,
\]
with f quadratic, and set \(P_F=\langle\nabla_A F,(q-1)A+bA^2\rangle_F\), \(q=\|A\|_F^2\). Use \(f',f''\) for values at \(a_*=1/R\). At the node the term of degree zero vanishes and
\[
 P_F=f'(a)\ell(a)+\left(f'\cdot(1/R+b/j)+(b/R)B\right)\sigma^2
                    +\left(f'/R-(b/R)G\right)p+O(D_j^3),\qquad
 \ell(a)=a(ja^2-1+ba).
\]
This follows directly from the spectral derivatives \(f'(a)/j+B(\lambda_i-a)\) and \(G\kappa_i\).

Take \(f'=j R e\). Then \(f'\ell'=-Y_a\) at the node, and the remaining constraints for \(1-Y-P_F\) to be positive quadratic there are exactly
\[
 f''<-\tfrac12 j M J,\qquad
      (b/R) B<\frac{M J}{2(j-1)},\qquad
      (b/R) G>f'/R-\tfrac12\langle t^2\rangle.                \tag{128.4}
\]
For verification, the jump identities yield
\[
 \begin{split}
 \langle t^2\rangle&=1-2je,\quad
 \langle t^2/z\rangle=(M+j)e/R,\\
 \langle t^2/z^2\rangle&=1/(j-1)-2e,\qquad
 \langle t^4/z^2\rangle=\langle t^2\rangle
                 -2R\langle t^2/z\rangle+M\langle t^2/z^2\rangle .
 \end{split}
\]
Use \(f(z)=t^2/z\) for the third identity; boundary terms vanish since \(j\ge2\). Consequently \(Y_{aa}+f'\ell''=j(M+j)J,\ \ell'=(M+j)/M\), giving the first condition after subtracting \(2f''\ell'\). This checks all coefficients in (128.4).

**The Codazzi constraint.** At the node the Hessian of F on symmetric matrices has active block \(f''(da)^2+B\|dA_{\rm act}^\circ\|^2\), inactive block \(G\|dA_{\rm inact}\|^2\), and mixed term \(2 R f'/j\) times the sum of squares with first index active and second inactive. On totally symmetric three-tensors \(T=\nabla A\) it is positive definite if \(B,G>0\) and
\[
 f''+\frac{2j(j-1)}{j+2}B>0,\qquad
 f''+2R f'>0 .                                              \tag{128.5}
\]
Indeed in the fully active part the trace-free cost is at least \(2j(j-1)/(j+2)\) times the squared mean traces by the symmetric Codazzi contraction, and their vanishing forces the full block to be measured by the trace-free cost. For each inactive derivative direction k the trace part of its active block also occurs among the mixed derivatives in active directions, at cost \(2R f'/j\) times the squared active-block norm. Use \(\|T_{\rm act,act,k}\|^2\ge j(da_k)^2\). The remaining entries already have positive coefficients. All margins are uniform in the number of inactive directions.

By (128.2), \(J>0\) and
\[
       2R f'-\tfrac12 jM J=\tfrac12 jM(4je-1)>0.
\]
Choose B strictly between
\[
           \frac{(j+2)M J}{4(j-1)}
             \quad\text{and}\quad
           \frac{R M J}{2b(j-1)} .
\]
This interval is nonempty precisely because \(b/R<2/(j+2)\), equivalently \(b<2/\sqrt{j+2}\). Now choose \(f''\) just below \(-jM J/2\), and G sufficiently large and positive. This achieves both (128.4) and (128.5).

The Hessian bounds persist in a fixed spectral neighborhood, uniformly in d. For example the smooth functions \(\sum_{\rm act}\lambda_i,\sum_{\rm act}\lambda_i^2\) are given by tracing the contour resolvent of A weighted by z or \(z^2\) around a fixed circle containing just the active cluster. Derivatives of orders two and three are uniformly bounded in the Hilbert norm by the resolvent bound and the trace inequality using two Hilbert-Schmidt factors; first derivatives are bounded by the fixed active rank. Also \(p=q-\sum_{\rm act}\lambda_i^2\). Thus F is smooth there despite ties. Combining the two jets gives \(1-Y\ge P_F+cD_j^2\) and \(D_A^2 F[T,T]\ge c|T|^2\). Finally \(DA=(1-q)A-bA^2\) gives \(E P_F=E D_A^2 F[\nabla A,\nabla A]\) by stationarity. This proves (128.1).

**What remains.** A chamber need not stay in a neighborhood of any one node. The local constants are not uniform as the pressure approaches its upper endpoint; nor does this construction glue the potentials across the complement of these neighborhoods. It identifies a sharp feasibility threshold for these local potentials, not an exact profile theorem by itself.

**Internal review.** Transport, Variations and the coordinator cold-read the jump-weighted chi moments, the normal Taylor remainder independent of inactive rank, and the Codazzi compatibility interval. The local calculation uses no shape enumeration. There is no established global entry into a near-node neighborhood.
