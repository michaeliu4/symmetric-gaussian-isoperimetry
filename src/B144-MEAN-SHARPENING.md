# B144. A smaller mean budget for the pressure .20–.22 trial

**Scope.** Retain the actual T133 maximizing contact and the same trial \(f\) as in B136, with global origin .22 and shoulder at most .96. B136's pointwise majorant and its variance/AM–GM estimate (136.1) are unchanged. Combine them with R176's independent defect estimate \(T<.339\) and \(L\le1.211T\). In particular \(L<.410529<.4106\). This gives a mean bound, not a pressure-strip exclusion.

For the eight successive support intervals with boundaries \(.50,.668,.684,.765,.802,.870,.924,.962,1-.118b^2\), the corresponding upper bounds on \(Ef\) are
\[
 .5090,\ .5092,\ .50925,\ .50925,\ .5088,\ .5080,\ .5068,\ .5056 .
\]
Use \(L_{\max}=.4106\) in the first three intervals and \(L_{\max}=1.787(1-y-.118b^2)\) on the rest (R173). The upper Curvature-variance inputs \(V_A\) are as in B136: \(2y-1\) first; \(1.330-1+B-b^2L\) on the next three; the remaining four affine \(da^2\)-bounds of R173 on the original high-y intervals. Use the unchanged four \((\mu,u)\) endpoints and the same pressure \(b=.20+.02\beta\). As before, the lower-\(\mu\) endpoint is multiplied by \(Q^2>0\). With each displayed target, the exact product Bernstein calculation on the entire corresponding box is strictly positive; no subdivision is used. The minimum of the 32 signs is \(>.00079781924\).

The trade replaces uncorrelated worst-case \(L\) and curvature bounds by the signed spherical variance estimate from R176 before the mean is priced. Field modifications that leave \(f\) unchanged, such as V149, do not affect this mean check. Author exact check complete; independently audited inputs B136 and R176, independent replay of this combination pending.
