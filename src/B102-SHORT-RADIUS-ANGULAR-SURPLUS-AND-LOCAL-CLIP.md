# B102. Short-radius angular surplus pays the local clipping cost at .15

Under the R193 hypotheses with \(x\le.152,\ 0<s\le.5\), use its two bracketing discrete nodes and its exact .005 ramp. The conclusion (193.1) improves on this sector to
\[
 4(1-Y_\alpha)\ \ge\ 4\overline{(1-Z)}+\delta_x\widetilde H
       +.700{\cal B}_1(s)G+.0380G .
\]
The extra term alone pays the V94 angular clipping debit here for the current two trial shapes \(h_L=1.28-.14s-.235s^2,\ h_H=1.28-.25s\), and any convex interpolation of them. This does not pay the derivative test or any other part of the integrated comparison.

**Scaled entropy.** In the \(u=1/s\ge2,\ \tau=2/(1+u^2)\le.4\) step of R193, take \(k=1.46\) and extend the cutoff in the scaled variable \(w\) to \(3.10\), not the old 2.95. The actual entropy variable \(z=\sqrt\tau w\) stays below 1.961, so all the original entropy estimates apply, and the hinge in \(Q\) is zero. Write \(M_i=\int_0^{3.10}w^i\,d\mu(w)\). One has
\[
 M_0>.99825107,\quad M_2>2.47,\quad
 M_1\le1.505,\quad M_4\le8.75,\quad M_6\le39.375 .
\]
The first two are alternating integrated Gaussian series; the others are the full moments. In \(L_1\), \(.15\tau w^3-kw\le0\), so use \(\eta- u\sqrt\tau w\le .91-w\). Its resulting moment divided by \(\sqrt\tau\) is at least
\(k(2.47-.91\cdot1.505)-.15(.4)(8.75)>0\).
The \(L_2\) moment divided by \(\tau\) is at least \(1.9004(2.47)-(.25+k/3)(.4)(8.75)>0\) after dropping the sextic term. Also \(Q(z)\ge1.056z^2-.279z^4-.013z^6\) since \(\omega\le1\) and the hinge is zero, so \(Q\)'s scaled moment is nonnegative. For \(L_4\) drop its positive octic term and use the full even moments for all others. Multiplying by \(X^4=.152^4\), the remaining debit is \(<.001776\) at \(\tau\le.4\). Thus the scaled moment in R193 is \(>.98729\).

**Nodal and clip prices.** In R193's chord computation the \(t=0\) complete Gaussian moment gives \(C_2<.621\). Thus the normalized chord loss is \(<2(.621)(.152)^2\), while the radial interpolation error is paid by the unchanged .005 ramp on this entire sector. Since \(C\Gamma(5/2)\ge.75\), the gain beyond \(.700{\cal B}_1\) is at least
\[
 [.75\cdot .98729-2(.621)(.152)^2-.700](8/5)^{5/2}G>.0380 G .
\]

For the V94 angular clipping term, put \(t=\kappa_i,\ \mu=sx,\ d_L(t)=1-b\min(t,L)\), \(L>1\), \(bL<1\). In general for \(\mu\le L\) the following exact refinement is useful:
\[
 \rho(t)-\rho(\mu)-(t-\mu)/d_L(\mu)^2
       \le\frac{b(t-\mu)^2}{d_L(\mu)^2d_L(t)},\qquad \rho(t)=t/d_L(t).
\]
Through L it is equality. Above L, after multiplying by \(d_L(\mu)^2 d_L(L)\) the difference of the right and left sides is \(b(t-L)(t-b\mu^2)\ge0\). When \(\mu\ge L\) the Jensen defect is nonpositive, since \(\rho(t)\le t/d_L(L)\). Averaging hence gives the upper coefficient \(b^2 h^2/[d_L(sx)^2 d_L(sp)]\) on G, where \(p=\max_i\alpha_i\). Here \(p\le x^{1/3}<.534\) and the clipping does not enter these denominators. Use \(h\le1.28-.14s\), and
\[
 (1-.0228s)\sqrt{1-.0801s}\ge(1-.0228s)(1-.0801s)
                      \ge 1-\tfrac{.14}{1.28}s .
\]
The upper coefficient is at most \((.15\cdot1.28)^2=.036864\). The surplus is spent here only once.
