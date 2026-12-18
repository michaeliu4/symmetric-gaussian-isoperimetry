# B073. Entropic localization of the high-angle region at small-pressure knots

**Scope:** at a hypothetical compact smooth convex T133 maximizing knot with the V96 moment estimates, \(0<b\le .01\), the Gaussian boundary probability of \(x>.20\) satisfies
\[
 \Pr(x>.20)\ \le\ \frac{7100\,b^2}{\log(1/(750b^2))-.921}.
\]
Here \(x=\sum(\kappa_i/s)^3,\ s=|A|,\ q=s^2,\ K=|\nabla A|^2-|\nabla s|^2\), and the Gaussian surface area density is normalized to probability. This is a large-constant \(O(b^2/\log(1/b))\) estimate, not a pointwise curvature cap, a bound on weighted \(s^3\) or gradient tails, or an exclusion of a knot.

## Clipped radial gradient budget

V96 gives \(H_0=E(1+s)(s-1)^2\le1.61b^2,\ E qx^2\le2.25b^2,\ EK\le.714b^2\), and \(X=1-Eq\ge b^2/2\) by the earlier pressure gate. Since \(E K/s=Es^3-Es+bE qx=H_0-X+bE qx\), we have \(E K/s\le2.61b^2\). Put \(J(s)=\min(s-1,1)\). Test \(\mathscr D s=-s(s^2-1+bsx)+K/s\) by J:
\[
 E[|\nabla s|^2;\ s<2]= E[s(s^2-1)J+bs^2xJ-KJ/s].
\]
For all s, \(s(s^2-1)J\le2(1+s)(s-1)^2\), \(qJ^2\le\tfrac43(1+s)(s-1)^2\), \(-KJ/s\le K/s\). Hence by Cauchy the gradient budget is
\[
 E[|\nabla s|^2;\ s<2]
 \le [3.22+2.61+1.5b\sqrt{4\cdot1.61/3}]b^2 <6b^2 .
\]
This uses \(b\le .065\) for the range of the V96 estimates. The Lipschitz test follows by approximation.

## Entropy

Let \(j=\arcsin(x^{1/3})\); the elementary gradient estimate in B069 gives \(q|\nabla j|^2\le K\) (truncate at \(x=1\)). Put \(\phi=\min(s,1)(j-.5)_+\). Its support lies inside \(x>\sin(.5)^3>.11\), so, splitting at \(s=.5\),
\[
 \Pr(\phi>0)\le 2.25b^2/(.25\cdot .11^2)+1.61b^2/.375<750b^2 .
\]
The clipped radial budget and the angular bound give \(\|\nabla\phi\|_2\le(\sqrt{.714}+(\pi/2-.5)\sqrt6)b\), so \(2E|\nabla\phi|^2<25b^2\). The larger-angle region with \(s\ge.5\) has \(\phi\ge .060\) because \(\arcsin(.20^{1/3})>.62\).

For the rest put \(\psi=(.8-s)_+\), supported on a set of probability \(<23b^2\) by \(H_0\). It is at least .3 on \(s\le.5\), and \(2E|\nabla\psi|^2<12b^2\). Apply [Brendle's submanifold log-Sobolev inequality](https://arxiv.org/abs/1908.10360) with either \(v=\phi\) or \(v=\psi\), in the normalization in B071:
\[
 E v^2\log(1/\Pr(v>0))\le\operatorname{Ent}_E(v^2)
             \le2 E|\nabla v|^2+[\log(\sqrt{2\pi}P)+b^2/2]E v^2 .
\]
Since \(P\le1\) and \(b\le.01\), the square bracket is \(<.921\). The lower bounds on the two test functions over the relevant regions give the stated sum because \(25/.060^2+12/.3^2<7100\).

The estimate gives a way to pay a bounded error supported on the high-angle region in an asymptotic argument. To use it for a global Simons comparison, radial tails and cutoff derivative losses would still have to be controlled. An argument limited to an already-exact central window does not add profile cases.
