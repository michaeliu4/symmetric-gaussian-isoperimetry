# R115. Gaussian comparison for the projective three-sphere

Uses only the published Ritoré–Ros (RP^3) profile (Theorem 8), not a general projective classification. Useful in [T101](T101-ALTERNATE-FOUR-DIMENSIONAL-HALF-MASS-ROUTE.md); not needed for S099.

## R115. A nearly sharp Gaussian lower comparator for the projective three-sphere

For normalized Riemannian perimeter on the unit \(S^3\) and antipodal symmetry,
\[
                J(v)\ge .9543\, e^{-\Phi^{-1}(v)^2/2}.
\]
This uses only the **dimension-three projective** classification of Ritoré–Ros, Theorem 8, pp. 302–303, [original article](https://www.e-periodica.ch/cntmng?pid=com-001%3A1992%3A67%3A%3A22#page=11). The quotient preserves both normalized area and normalized volume. It does not use a classification in any other projective dimension.

It suffices to treat \(0<v\le1/2,\ z=-\Phi^{-1}(v)\ge0,\ I=\phi(z)\), where \(\Phi,\phi\) are the standard normal cdf and density. For the Clifford torus,
\(2\sqrt{v(1-v)}\ge e^{-z^2/2}\): the Gaussian probability of \([-z,z]^2\), equal to \((1-2v)^2\), does not exceed that of its circumscribed disk, \(1-e^{-z^2}\). For antipodal cap pairs it suffices by monotonicity to use caps of mass v rather than \(1-v\). With j and \(\theta\) as in R113 set
\[
     R=j/I,\qquad W=j'I-jz,\qquad
     R'=W/I^2,\qquad W'=R-2\csc^2\theta/R
\]
(primes here in v). At a zero of W, \(R=2\cot\theta/z\), so \(W'\) has the sign of \(2\cos^2\theta-z^2\). This latter sign changes just once from minus to plus: the difference \(\Phi(-\sqrt2\cos\theta)-v\) starts positive, ends negative at \(v=1/2\), and has derivative in \(\theta\)
\[
             \sin\theta(e^{-\cos^2\theta}/\sqrt\pi-4\sin\theta/\pi).
\]
This derivative is positive then negative, since \(\sin\theta\, e^{\cos^2\theta}\) increases until \(\pi/4\) and thereafter stays at least 1. A simultaneous zero of W and \(W'\) would have \(W''=4\cot\theta\,\csc^2\theta/(jR)>0\), so is not a minimum of R. Thus at most one interior minimum occurs, at an upward crossing of W. The left endpoint gives \(R\to\infty\) by the elementary Gaussian tail bound \(I\le v(z+1/z)\) and \(j\asymp v^{2/3}\), and \(W(1/2)>0\).

Here are strict elementary enclosures locating the minimum (rows ordered in z):
\[
\begin{array}{c|c|c|c|c}
z&v&\theta&I&W\\
.704&(.24071638,.24071640)&(.8708347,.8708348)&(.3113783,.3113784)&(.00010,.00012)\\
.705&(.24040511,.24040513)&(.8704166,.8704168)&(.3111590,.3111591)&(-.00020,-.00018)
\end{array}
\]
They follow, for example, from \(3.141592653<\pi<3.141592654\), sine/cosine through degrees 15–18, the alternating exponential through terms 10–11 in \(-z^2/2\) (integrate termwise for \(\Phi\)), and substitution at the bracket endpoints into the defining v formula. On this interval \(R>2.38\) and \(2\csc^2\theta<3.5\), so \(W'>0\). Thus
\[
 \left|\frac{d}{dz}\big(j e^{z^2/2}\big)\right|=\frac{\sqrt{2\pi}|W|}I<.0017.
\]
At z=.704, \(j>.74487\) and \(j e^{z^2/2}>.95433\), proving the stated bound. If only .95 is needed, \(j>.7443\) throughout this interval and \(.7443 e^{.704^2/2}>.9535\) already suffice.