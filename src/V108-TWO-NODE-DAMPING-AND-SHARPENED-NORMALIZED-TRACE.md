# V108. The two-point damping envelope bounds the normalized trace

Use all assumptions of V107, in particular an actual positive maximizing exterior-hazard T133 contact, \(0<b\le.10\). There is **no pointwise curvature ratio restriction**. With d the hypersurface dimension, \(a=1/U,\ y=a/b=A_0,\ \ell^2=d a^2\), we obtain
\[
                  \ell^2<1.32,\qquad \ell^2\le 2y.                 \tag{108.1}
\]
The main savings over T142 are a Hermite minorant in the *reciprocal of the mean principal operator*, retaining the signed trace, and taking account of the sign of each variance coefficient before estimating the ambient normal block. Neither step assumes commutativity of the second and first moments of curvature.

## 1. Damping and the signed trace

Use V107 notation \(M=EA,\ Z=EA^2,\ S=E\nu\nu^\top\), \(W=W(1)=E\operatorname{tr}\varphi(A)\) for \(\varphi(t)=t(t-a)^2/(1+t)\). Then
\[
 W/b<(1+b/\omega)(1-y)-bL/\omega,\qquad .702<\omega<.76,
 \quad M\succ .495 b I,\quad S\preceq Z/(1-.45b)\prec .117I .
\]
S80 gives \(\ell^2\le(2+X)y-3a^2=2y-b^2y(2y-L)\le 2y\). Thus restrict to \(y\in[.66,1]\). In an orthonormal eigenbasis \(e_i\) of M let \(m_i\) be its eigenvalues, \(V_i=E|(A-M)e_i|^2,\ V_M=\sum V_i\). In particular
\[
 \sum_i m_i(m_i-a)=-(\Lambda+V_M),\qquad
 \ell^2=1+\|M-aI\|_F^2+V_M-ba+\Lambda-a^2 .
\]
Here the ambient dimension is \(d+1\) and \(a\operatorname{tr}M=1-ba\).

In each such direction apply the tangent at \(m_i\) to the spectral distribution of A. For \(m,t\ge0\) exactly
\[
 \varphi(t)-\varphi(m)-\varphi'(m)(t-m)=(t-m)^2
       \left[1-\frac{(1+a)^2}{(1+m)^2(1+t)}\right].
\]
Consequently \(W\ge\sum_i[\varphi(m_i)+(1-(1+a)^2/(1+m_i)^2)V_i]\). To exploit the signed trace use
\[
 \tau=1+a,\quad r_0=1-y/.495,\quad C=4/(1/.495+b),\quad
 \beta=-r_0-y/C,\qquad \epsilon=-r_0\tau/4.
\]
For \(r_i=1-a/m_i\in[r_0,1)\), the following minorant is exact at \(r_0\) and tangent at \(\tau/2\):
\[
 \frac{\varphi(m_i)}{b C m_i^2}-(r_i^2+\beta r_i-\epsilon)
   =\frac{(r_i-r_0)(r_i-\tau/2)^2}{\tau-r_i}\ge0 .
\]
Summing and using \(\|M\|_F^2\le1\) gives
\[
 \ell^2\le1+W/(b C)+\epsilon-ba-a^2+(1+\beta)\Lambda+\sum_i B_iV_i,
\quad B_i=1+\beta+\frac{(1+a)^2/(1+m_i)^2-1}{b C}.                   \tag{108.2}
\]

## 2. Projected variance

We have \(1+\beta\le1.516 y,\ .505<1/C<.531\), and
\[
 B_i\le J=2.606y-.539,\qquad (B_i)_+ m_i^2\le 3.55 b^2 y^3 .
\]
Indeed for \(m_i\le a\) the second term in \(B_i\) is at most \(1.09(y-m_i/b)\) because \(2+a+m_i\le 2(1+m_i)^2\) by \(a<3m_i\). This proves both claims there since \((1.516+1.09(1-r))r^2<3.55\) on [0,1]. For \(m_i\ge a\) set \(r=m_i/a\). Then \(B_i\le y[1.516-(r-1)/(1+.1r)^2]\). On [1,4] multiply the required scalar inequality by the denominator: the quartic
\[
 3.55(1+.1r)^2-r^2[1.516(1+.1r)^2-(r-1)]
\]
has Bernstein coefficients \(>.086\) cutting at \(2,2.25,2.5\). Beyond 4, \(B_i<0\) by monotonicity of the original expression.

Let \(W_0=A/s+x\nu\nu^\top,\ C_0=EsW_0/m,\ m=Es,\ D=Esx\nu\nu^\top\), so that \(m C_0=M+D\). Orthogonality \(A\nu=0\) gives, with \(\nu_i=\nu\cdot e_i\),
\[
 V_i=E|(sW_0-mC_0)e_i|^2-E q x^2\nu_i^2
                 +2m_i E s x\nu_i^2+|D e_i|^2 .
\]
By Cauchy, \(|D e_i|^2\le\|S\|_{\rm op} E q x^2\nu_i^2\). Thus the last three terms together are at most \(m_i^2 E\nu_i^2/.883\) by square completion. Discard indices with \(B_i\le0\) *before* applying this estimate. Since \(\operatorname{tr}S=1\), we get
\[
 \sum_i B_i V_i\le J E\|sW_0-mC_0\|_F^2+4.03b^2 y^3 .
\]
In V107 notation, writing \(N=E q\|W_0-C_0\|^2\),
\[
 b^{-2}E\|sW_0-mC_0\|^2\le 2N/b^2+2\|C_0\|^2h
 \le3.82k+2.448 h\le 3.82(T+.014)+.035+3.672L.
\]
Indeed \(N/b^2\le(3.574k+.306h)/1.875,\ \|C_0\|^2\le1.06\), and
\(k\le T+.014,\ h\le L+.014+\sqrt{L(T+.014-k)}\), so the last step just uses AM–GM.

## 3. Endpoints

By (107.6),(107.8) with \(p=.014,\ c=1.34,\ f=1.08,\ g=1\), the \(bL\) term cancels favorably and
\[
 T\le 1.143(1-y)+.1[1.34T+2.42\cdot.014+.590T],
\quad T\le T_+=1.417(1-y)+.0043,\quad L\le1.05T_+ .
\]
Apply (108.2), using \(-bL/(\omega C)\le-6.64 b^2 L\). This gives
\[
 \ell^2-1\le .607(1-y)+\tfrac14(1+.1y)(2.021y-1)+b^2\left[
 4.03y^3-y-y^2+J(3.82(T_++ .014)+.035)+(3.672J+1.516y-6.64)L\right].
\]
Use \(3.673J\) instead of \(3.672J\) for the following check. The bracket is maximized over L at 0 or \(1.05 T_+\), and the maximum is nonnegative since \(4.03y^3-y-y^2>0\) on \([.66,1]\). Set \(b^2=.01\). Subtracting the displayed upper bound from .32 gives cubic Bernstein coefficients on \([.66,1]\) exceeding .00104 and .00404, respectively. This proves (108.1).
