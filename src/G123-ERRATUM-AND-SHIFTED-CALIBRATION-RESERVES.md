# G123 erratum and scalar reserves for the shifted comparison

In the last displayed chain of G123, replace the linear term \(.614656x\) by \((.614656/1.00367)x\). The centered lower pressure cost follows from \(U\le R\le1.00367\sqrt d\), not \(U\le\sqrt d\). The earlier lower estimate on \(y=(U-b)/\sqrt d\) does not change: there the exact \(U\) already appears on the left. All preceding angular inequalities are unchanged.

At half mass the required contradiction is now the strict positivity of
\[
 .538[(.614656/1.00367)x-.307x^2-.22254]+.27(.844 x-1)^2.
\]
The unconstrained quadratic minimum exceeds .00350 (positive leading coefficient); this proves the same G123 exclusion. In G127 use .22276 and .8448 in these same slots; the corrected minimum exceeds .00433. Exact BigInt checks for both are attached. Consequently the inputs to B057 and G127 hold with the same scope and constants.

For the G127 extension, B055's high-sector proof applies to the tilted weight \(p_*\) as long as \(p_*/c_*\le1+.05570a^2\): replace .05966 by .05969, and .23864 by .23876. The inequality \(Y_{\rm new}\le1\) still holds by \(Z\le.999,\ a^2\le1/78\), and the unchanged centered price \(>.251a^2\) leaves a reserve \(>.01224a^2\). In the B056 middle range retain the explicit difference \((.218308-4\cdot.05969\cdot.913)a^2>.0003a^2\); in its central large-angle range leave the bound \(>.00273\). The G126 signed weights and both final radial coefficient rows give reserve at least \(.00009/1.13\) (the clearing multiplier is bounded above by \(1+\xi^2<1.13\)). These give the .00002 \(a^2\) reserves requested in G127, without changing any of the scalar polynomials.
