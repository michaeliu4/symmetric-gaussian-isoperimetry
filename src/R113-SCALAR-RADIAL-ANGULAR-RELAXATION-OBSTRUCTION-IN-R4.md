# Dimension four: angular obstructions and symmetry tests

# R113. The exact radial-mass and antipodal-angular-profile relaxation is too weak

The coordinator independently checked the cap and torus formulas, the exact integration by parts, and [all scalar brackets](R113-rational-slice-obstruction.py). [Output](R113-rational-slice-obstruction.out).

Put \(\rho(r)=r^3 e^{-r^2/2}/2\) and let \(J\) be the normalized antipodally invariant isoperimetric profile on the unit three-sphere. The standard radial projection lower bound with \(v(r)\) the fraction of E on each such sphere is, in the absolutely continuous case,
\[
              P(E)\ge \mathcal P(v)=\int_0^\infty\rho(r)\sqrt{v'(r)^2+J(v(r))^2/r^2}\,dr .
\]
Even using the *true* angular profile, one cannot deduce the Gaussian ball bound at half by this functional alone. Namely there is an actual half-mass cylindrical occupancy v with
\[
                         \mathcal P(v)<.5736<J_4(1/2).
\]
The cylinder itself has perimeter above .588, not a counterexample to Barthe.

Write \(L=\log 2,\ t=r^2/2,\ v=\min(1,L/t)\), the angular fraction for \(\{x_1^2+x_2^2<2L\}\). The squared fraction of total length in those two coordinates is uniform on [0,1] under spherical probability, by the elementary polar Jacobian. Its Clifford torus boundary at occupancy v has perimeter \(2\sqrt{v(1-v)}\). At \(w=\min(v,1-v)\), an antipodal cap pair or its complement gives the further upper bound
\[
 J(v)\le j(w)=\frac4\pi\sin^2\theta,\qquad
 w=\frac2\pi(\theta-\sin\theta\cos\theta).
\]
These are explicit competitors, requiring no isoperimetric classification. With \(A(w)=w(1-w)-j(w)^2/4\), one has
\[
 j'=2\cot\theta,\qquad A''=-\csc^2\theta,\qquad
 A(0)=0,\quad A(.2)>.0465,\quad A(.41)>0 .
\]
Indeed for the last two values \(\theta<.814,1.067\) respectively, giving \(j<.6731,.977\). Thus \(A_+\) dominates the piecewise linear tent of height \(a=.0465\) at .2 with endpoints 0 and .41.

The torus integrand in \(\mathcal P\) gives exactly \(\sqrt{2L}e^{-t}dt\) for \(t>L\), zero before. The cap choice there reduces it by a relative fraction at least \(A_+(w)/(2v)\), since \(v_r=-2v/r\) and \(\sqrt{1-x}\le1-x/2\). The resulting lower bound on this saving is especially simple in t: each linear segment of the tent divided by \(2v\) is affine in t. On the upper tail it is a ramp rising from 0 at \(L/.41\) to \(a/.4\) at \(L/.2\), then constant. At the low end it is a tent of height \(a/1.6\) at \(L/.8\), vanishing at L and \(L/.59\). Thus with \(g(s,t)=(e^{-s}-e^{-t})/(t-s)\), integration by parts gives the saving in units of \(\sqrt{2L}\) at least
\[
 \frac a{.4}g(L/.41,L/.2)
 +\frac a{1.6}\big[g(L,L/.8)-g(L/.8,L/.59)\big]>.01002+.00282 .
\]
It follows that \(\mathcal P(v)\le 1.17742(.5-.01002-.00282)<.5736\). Meanwhile \(J_4(1/2)=t\sqrt{2t}e^{-t}>.5740\) at \((1+t)e^{-t}=1/2\), \(1.6783<t<1.6784\). All displayed rounded enclosures follow, for example, from \(.69314718<L<.69314719,\ 3.14159<\pi<3.14160\), alternating sine and cosine bounds through degrees 15–18, and the adjacent degree 25–26 exponential bounds. The logarithm range can be checked by exponentiation.

The loss is geometric: the cheap angular slices alternate between distinct topological types (caps and tori). The vertical derivative of their *mass* cannot see the costs of switching types or rotating the slices. This leaves possible stronger reductions with orientation, topology, stress or seam information.
