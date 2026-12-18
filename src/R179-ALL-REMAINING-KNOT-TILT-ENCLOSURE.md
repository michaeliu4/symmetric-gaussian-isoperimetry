<!-- Higher-pressure/structural continuation, separate from V105. Verify the scope and standalone audit before using in a profile conclusion. -->

# R179. A uniform secant pressure and normalization estimate at all remaining knots

Use the T133 knot hypotheses with \(k\ge8,\ 0<b\le.38\). Write \(u=k^{-1/2}\), \(w=\tau_{k,k+1}\), and \(c=\pi^{-1/2}\). The actual T131 secant coefficients satisfy
\[
 \boxed{\quad |\gamma-b|\le.0852u^3,\qquad
       1+b^2/6-.020u^4\le C/c\le1+b^2/6+.055u^4 .\quad}             \tag{179.1}
\]
Here \(u<b\); in particular at \(b\le .10\) the relative tilt error is at most .000852. There is no integration assumption on the curvature of the actual competing boundary. Only the scalar knot facts below are used.

## 1. Two small cap areas

Write \(r_i=b_i(w),\ i=k,k+1\). From **S98s (s.1)** at \(k\ge9\) and **V77 §1** at \(k=8\) we have
\[
 u<r_{k+1}<b<r_k\le u+.413u^3,\qquad r_k-r_{k+1}\le.17u^3 .
\]
At rank eight explicitly \(.35531689<r_9<r_8<.3625147929\). For \(r\in[u,r_k]\) let \(R_i(r)-(i-1)/R_i(r)=r\), \(m_i(r)=F_i(R_i(r)),\,p_i(r)=\rho_i(R_i(r))\). Write \(d_i=2-r/R_i\); then \(R_i\ge1/u,\ d_i\ge 2-.38/\sqrt8>1.865\), and
\[
 m_i'=p_i/d_i,\quad p_i'=-r m_i',\quad
 |(\log m_i')'|=\left|\frac{-r+1/R_i-r/(d_i R_i^2)}{d_i}\right|\le.21 .
\]
In this interval each
\[
 h_i=p_i(b)+b(m_i(b)-w)-j_i(w)
     =\int_{r_i}^{b}(m_i(r)-w)\,dr\ge0
\]
is a cap cut off by a tangent. The derivative comparison gives
\[
 h_i\le\tfrac12 e^{.21(r_k-r_{k+1})}|b-r_i||m_i(b)-w| .
\]
The secant equations at the paired masses imply
\[
     \gamma-b=\frac{h_k-h_{k+1}}{m_{k+1}(b)-m_k(b)}.
\]
These masses straddle w. Use the larger cap and \(.085e^{.21\cdot.17/8^{3/2}}<.0852\).

## 2. Retaining the quadratic term of C

At \(r=u,\ i=k\), \(R_k=1/u\). Set \(A=p_k(u)/c,\ B=(m_k(u)-1/2)/c\). Then
\[
 .0137u^4\le A-1+u^2/6\le.0167u^4,\qquad
 -.0022u^3\le B-u/3\le.0047u^3 .                                    \tag{179.2}
\]
Indeed for \(u\le1/3\), S98s §1 (R6/R139) gives
\( -u^2/6\le\log A\le-u^2/6+u^6/45\)
by integration of the L bound. The cubic lower and quadratic upper Taylor bounds on the exponential give the A assertion. Also
\[
 A(1/3+.05u^2)\le B'\le A(1/3+.0695u^2)
\]
as functions of the baseline parameter. Use \(1-u^2/6\le A\le1-u^2/6+.0167u^4\); this gives \(1/3-.0066u^2\le B'\le1/3+.014u^2\), then integrate. At \(k=8\),
\[
 A=\sqrt\pi\,8^{7/2}e^{-4}/48,\quad B=\sqrt\pi(1/2-(1+4+8+32/3)e^{-4}).
\]
The two normalized remainders are in \((.01646,.01648),(.00158,.00159)\) respectively, e.g. by the first 41 Taylor terms for \(e^{-4}\), \(3.1415926535<\pi<3.1415926536\).

For \(u\le r\le b\), \(.487\le m_k'(r)/c\le .537\), since \(p_k(r)/c\le A\le1,\ p_k(r)/c\ge e^{-u^2/6-.38\cdot.413u^3/1.86}\). Put \(t=b-u\). Thus \(0<(m_k(b)-1/2)/c<.362u\) and
\[
 \frac Cc-1-\frac{b^2}6
 =A-1+\frac{u^2}6+b(B-u/3)
 +\int_u^b\frac{m_k(r)-m_k(u)}c\,dr-\frac{t^2}6
 +(\gamma-b)\frac{m_k(b)-1/2}c.
\]
The integral minus \(t^2/6\) is between zero and \(.102 t^2\), and \(b/u\le1.052\). Dividing by \(u^4\), the lower and upper estimates are therefore
\[
  .0137-.0022\cdot1.052-.0852\cdot.362>-.020,\qquad
  .0167+.0047\cdot1.052+.102(.413)^2/8+.0852\cdot.362<.055 .
\]
This proves (179.1).

## 3. An optional variation bound inside a fixed pressure bracket

Keep k and w fixed and allow b to run from \(r_{k+1}\) to \(r_k\). With \(\Delta m=m_{k+1}(b)-m_k(b)\), the differentiated secant equations give
\[
 \gamma'=(b-\gamma)(\log\Delta m)',\qquad
 C'=(\gamma-b)m_k'+\gamma'(m_k-1/2).
\]
In particular \(\gamma\) increases to one maximum at the unique solution \(\gamma=b\) and then decreases. Indeed \(m_k'>m_{k+1}'\) since \(p_k-p_{k+1}=\gamma\Delta m>0\) and \(d_k<d_{k+1}\); \((\gamma-b)\Delta m\) has derivative \(-\Delta m\) and opposite signs at the endpoints.

For explicit bounds use \(r_k-r_{k+1}\ge.307\cdot.46u^3\) by integration of the lower \(-D_{wt}\) bound in S98s §1 for k at least 9, and the V77 brackets for k=8. On the bracket \(m_{k+1}'\ge .487c\) too: at \(r_{k+1}\) the two profiles have common value \(p_k(r_k)\), and on varying r further use the same logarithmic derivative bound \(.38/1.86\) on \(-\log p_{k+1}\) over length at most \(.17u^3\). In particular \(e^{-u^2/6-.38\cdot.583u^3/1.86}/2>.487\). We have \(p_{k+1}\le c,\ \Delta m\ge.487 c\cdot .307\cdot .46u^3\), and \(1/R_k-1/R_{k+1}\le1/\sqrt{k-1}-1/\sqrt{k}\le.553u^3\) by differentiating the map in R165. Consequently
\[
 0<-(\log\Delta m)'=\frac{\gamma}{d_k}
 +\frac{p_{k+1} b(1/R_k-1/R_{k+1})}{d_kd_{k+1}\Delta m}
 \le 2.88 b.
\]
This gives \(|\gamma'|\le .246\,b u^3,\ |C'|<.058 c u^3\). These bounds are within the paired family, not derivatives of a presumed branch of geometric minimizers.