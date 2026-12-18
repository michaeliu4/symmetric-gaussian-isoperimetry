# S98zzh. The projected normal square does not need symmetry

Use the smooth Gaussian stationary T149 core (\(A=d\nu,\ H=u-b,\ \Pi=I-\nu\nu^\top,\ q=\operatorname{tr}A^2,\ s=\sqrt q,\ Z=E q\nu\nu^\top,\ S=E\nu\nu^\top\)) with ordinary even volume-preserving stability. The following extends the R170/T170 normal-square estimate to arbitrary constant ambient matrices and thus allows application **after** the mean tensor has been shifted. This is a covariance estimate only.

## 1. The skew part is an orthogonal flux

For any constant real matrix B, write \(h=\nu^\top B\nu,\ Y=|BZ^{1/2}|^2,\ v=\operatorname{Var}_q h=\min_c E q(h-c)^2\), unnormalized. Then
\[
 E(h-Eh)^2+5v\le4Y,\qquad \sqrt v\le (2/\sqrt5)|BZ^{1/2}|.       \tag{H.1}
\]
Indeed for any skew K the tangent vector \(AK\nu\) is divergence-free in Gaussian measure, since \(\operatorname{div}_\gamma A=\nabla H-AX=0\), \(X=x-u\nu\), and \(\operatorname{tr}(A^2K)=0\). As in S98zzf, \(\nabla h=2A(\operatorname{sym}B)\nu\) is orthogonal in integral to \(A(\operatorname{skew}B)\nu\). Thus
\[
 E(1+q)(h-Eh)^2\le E|\nabla h|^2
 =4E|AB\nu|^2-4E|A(\operatorname{skew} B)\nu|^2
 \le4E q|\Pi B\nu|^2=4(Y-E qh^2).
\]
This proves (H.1); in particular no replacement of B inside Y by a symmetric part was made. One may freely replace B by \(B-cI\) on the right, or by \(B^\top\), but no such optimization is needed below.

## 2. Applying the estimate

In the notation of T170 §4 take exactly \(B=PC\), where
\(W=\alpha+x\nu\nu^\top,\ \alpha=A/s,\ x=\operatorname{tr}\alpha^3,\ C=E(sW)/m,\ m=Es,\ U'=W-C,\ N=E q|U'|^2,\ N_\nu=E q|U'\nu|^2\), and \(P=L/\sqrt t-ea I\) is constant. Use the same bounds \(\delta\ge ea,\ X_0\ge1/\sqrt t,\ r_*<m\), with \(X_0\) the T170 §5 X. Retain the centered decomposition
\[
 \frac{y'}{\sqrt t}=
 (\Pi U'):L/\sqrt t+ea\,\nu^\top U'\nu-\nu^\top PC\nu
 +\text{constant}.
\]
By (H.1), if \(\sigma\ge2/\sqrt5\), the q-weighted standard deviation of the third term is at most
\[
 \sigma|PCZ^{1/2}|\le
 \sigma\frac{|PM Z^{1/2}|+(X_0+\delta)r_*\sqrt{N_\nu}}{m-r_*},
\]
by the unchanged row Cauchy of T170. Use the triangle inequality and then Cauchy with \((\sqrt{N-N_\nu},\sqrt{N_\nu})\) for the three terms, obtaining
\[
 \sqrt{\operatorname{Var}_q(y'/\sqrt t)}
 \le
 \sqrt N\sqrt{X_0^2+\left[\delta+
              \sigma\frac{(X_0+\delta)r_*}{m-r_*}\right]^2}
 +\sigma\frac{|PMZ^{1/2}|}{m-r_*}.
\]
Consequently **replace**, rather than multiply, T170 §5's old factor \(.895+.105r_*/m_0\) on both \(\beta,A_T\) by \(\sigma=.895\) (or \(.89443\)); in J, multiply just \((X_0+\delta)r_*/(m_0-r_*)\) by the same \(\sigma\). The remaining estimates and the sign of the loss are unchanged. The variance comparison permits \(e=0\); if also \(\varepsilon=1\) there is no covariance penalty from §1 of T170, so omit that term identically instead of evaluating a formal \(0/e\). The same substitution applies at lower and upper pressure elsewhere when the T162/T170 mean-tensor estimate is available. The constant-replacement argument is independent of \(L_0,T\) and does not use any positivity of \(L_0\).

## 3. Optional retained norm at small T

On any range with \(\|S\|\le s_+\) (operator norm), \(Z\succeq (\mu b)^2 I,\ m\le1,\ \operatorname{Var}s\le b^2 V\), define
\[
 c=\frac{\sqrt{(1+s_+)V}}{\mu}.
\]
Then the same replacement holds for any \(\sigma>0\) satisfying \(5\sigma^2+(\sigma-c)_+^2\ge4\). Indeed
\[
 \sqrt v\le\|s(h-Eh)\|_2\le m\sqrt{\operatorname{Var}h}
                +b\sqrt V\,\sup|h-Eh|
 \le\sqrt{\operatorname{Var}h}+c\sqrt Y.
\]
Here \(|\nu\nu^\top-S|^2\le1+\operatorname{tr} S^2\le1+s_+\) pointwise and \(Y\ge(\mu b)^2|B|^2\). Now apply (H.1). For example \(s_+\le.30,\ \mu=.480,\ V\le.01\) gives \(\sigma=.852\), since \(5(.852)^2+(.852-\sqrt{.013}/.480)^2>4\). In S98zzf's scope one may use \(s_+=z_+/.846\) and \(V=V_0\) from T170 adapted to the box. Use the improved factor on a whole box only when its hypotheses hold on that whole box.
