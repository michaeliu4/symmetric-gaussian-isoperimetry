# R243-low. The translated reciprocal column covers the negative support and low positive support

Optional replacement of part of V245 §2–3. Same k=11,12, \(k\le d\le k+2\) positive dimension-free T133 hypotheses and spare-line comparison as T236, V245 and R242-central. Here \(B=b/a,\ L=a^2(|y|^2-E|y|^2),\ p=au,\ D=1+D_*+L-p^2,\ r=1+BL/4\). Use V245 §1 for centering and exactly its field with S99v choices
\[
 (\alpha,\beta,\sigma,R)=(.85,.16,.90,.17),\quad
 \eta=\min(8L_+^4/27,L_+),\quad c_0=.018,\quad \lambda=0 .
\]
No additional drift is used. The following is still an exact polynomial certificate; it replaces all adaptive choices on the indicated sectors by the same inverse translation with a different quadratic weight at the two radial signs.

## 1. Graph

Use V251 §§1–3 with \(i=2.34,\ \kappa=1.300,\ m=1.044\). Both the accretivity and the shifted norm bound are actual T236 §5 bounds. Set \(I=(B/.30731)^2\le1/\epsilon\), \(\tau=.40270I+B/p\) by the position gap \(1.690\); the coefficient of \(1/\epsilon\) is nonnegative. Use
\[
 r_1=.45Bp^3,\quad s_1=t=c=0,\quad d_{\rm aux}=\begin{cases}.10p^4&L\le0,\\ .25p^4&L\ge0,\end{cases}
 \qquad f=4(r-p)^2/p,\quad \delta=.08(p^{-2}-.90).
\]
These are local multipliers only. In particular either formula suffices at zero. There is **no** positive-part cutoff in f. We use this only up to \(p=1.015\), so \(\delta>0\). In V251's \(a_0=\tau-r_1^2/d_{\rm aux}\), the subtraction is \(2.025B^2p^2\) or \(.81B^2p^2\) respectively. The V251 vector identities and the concave \(-D^2/(R+\delta D)\) comparison are unchanged. The pressure endpoints are \(0,D_+=1+\Delta+L-p^2\), writing \(D_*=D+p^2-1-L\) in the same signs at both endpoints. At \(L=1.50\) take the adverse left derivative of the taper as in V245.

## 2. Negative L needs no polynomial test at zero

At \(L\le0\) and \(p\le.96\), take
\[
 \Delta=.195-1.80(B-1.054)_+ .
\]
This bounds \(D_*\) from above by T236 and the convex rank roof \((13+B)(.30731/B)^2-1\), smaller than the second affine arm at both 1.054 and 1.160.

With \(z=(p/r^2-1/p)/2\), \(t_0=p-r\), we have \(z^2\ge t_0^2/p\) since \(0<r\le1\) and \((p+r)^2\ge4pr\). The zero endpoint constant is bounded below by
\[
 \frac{.85(2I-B/p)-4m^2}{p}t_0^2-.32Bp t_0L+
   [.16 Bp(1-B/2)-.018]L^2 .
\]
This follows directly by \(p-1=t_0+BL/4\). The two square coefficients exceed 11.47 and .009, and \(.32Bp<.36\), so this is positive definite. This is also the needed constant sign at physical \(D=0\).

For the four remaining polynomial signs, divide the B interval at 1.054. Write
\[
 L=(p^2-1-\Delta)(1-u)+L_+^{\,\mathrm{end}}u,\qquad 0\le u\le1 .
\]
Use the following three p intervals on each B arm:
\[
\begin{array}{c|c|c}
p& L_+^{\,\mathrm{end}} &\text{upper B allowed}\\ \hline
[.35,.82]&0&1.160\\
[.82,.92]&0&1.160\\
[.92,.96]&-.28&1.093
\end{array}
\]
Indeed if \(p\ge.92,\ L\le-.28\), then \(p^2\le.915\) and \(\Delta\ge.1264\), forcing the indicated upper B. If a segment reverses outside the feasible domain, the polynomial sign on the extra segment does not demand any geometric conclusion there.

## 3. Positive L

Use \(\Delta=.195\) for all positive L, and the full interval \([1.018,1.16]\) of B in the three rectangles
\[
 [0,.25]\times[.35,.92],\qquad [0,1.50]\times[.35,.90],
 \qquad [.25,.45]\times[.35,1.015]
\]
for \((L,p)\). Here the zero constant sign is included as a polynomial as in V251.

## 4. Verification and scope

R243-low.py uses the five cleared signs and the normalized binomial substitution of V251 §3, omitting the third sign only when proved above by the quadratic at zero. Python with SymPy, no arguments, assertions active. R243-low.out gives all normalized minimum coefficient floors in units \(10^{-8}\) in increasing order of the displayed regions, first the lower B arm, then the upper B arm, then positive L. These are checks of whole domains, not of sample points.

Together with R242-central and the S99v tail (or R241-analytic-tail), the only remaining positive strips are
\[
 .25\le L\le.45,\ p\ge1.15,\qquad .45\le L\le1.50,\ p\ge.90.
\]
The original V245 comparison remains needed there absent any further replacement. No change of the field at any support or pressure seam occurs.