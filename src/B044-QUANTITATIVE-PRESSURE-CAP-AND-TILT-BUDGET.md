# B044. The ordinary pressure cap pays jointly for tilt and nonumbilicity

Use [G029's R27 input](G029-OFF-HALF-FINITE-ATTAINMENT.md): a smooth compact centrally symmetric convex stationary body in effective dimension \(n=d+1\ge2\), ordinarily stable under even volume-preserving variations, has \(H=u-b\) with \(b>0\). Write \(E\) for probability-weighted Gaussian surface averaging, \(q=\operatorname{tr} A^2\), \(U=Eu\), \(X=x-u\nu\), and let \(r-d/r=b\). R27 gives
\[
(n+2)b\le(3-Eq)U,\qquad b\le U\le r.
\]
No additional Gaussian line is used in either this input or the refinement below. Everything concerns the given convex core.

Put \(e=r-U\), \(\delta=2r-(n+1)b\), and
\[
S=E|A-HI/d|^2+\operatorname{Var}(u)/d .
\]
Here \(I\) is the tangent identity. Then
\[
\frac b r e+\frac{3r-2b-e}{d}e^2+US\le\delta,\qquad
E|x-r\nu|^2=(2r-b)e.                                      \tag{44.1}
\]
In particular the pressure slack controls both the normal-ray tilt used in R107 and curvature dispersion, without any stationarity assumption at the reference sphere beyond its scalar radius \(r\). For example \(S\le\delta/U\) and
\[
E|x-r\nu|^2\le(2r-b)\min\left\{\frac r b\delta,\ \sqrt{\frac{d\delta}{2r-b}}\right\}.
\]
One can retain the two simultaneous terms rather than taking either separate relaxation.

Indeed \(Eq=(U-b)^2/d+S\). For \(g(s)=3s-s(s-b)^2/d\) we have \(g(r)=2r+b\), \(g'(r)=b/r\), and
\(g(r)-g(r-e)=(b/r)e+(3r-2b-e)e^2/d\) exactly. Subtract R27 from \(g(r)\). For the second assertion the drift equation
\[
D_\gamma(|x|^2/2)=d-uH-|X|^2=d+b u-|x|^2
\]
gives \(E|x|^2=d+bU\); expand \(E|x-r\nu|^2\) and use \(d=r(r-b)\).

At the extreme pressure \(b=2/\sqrt{n+1}\) there is equality in the cap, \(\delta=0\), and (44.1) forces \(x=r\nu\) everywhere, hence the centered sphere. Conversely the sphere with \(r=\sqrt{n+1}\) is ordinarily even volume-stable: its first nonconstant even eigenvalue \(2n/r^2\) equals \(1+d/r^2\). Thus the rigidity takes place at the sharp ordinary pressure endpoint. This does not prove a sign over the complete contact aperture, and (44.1) does not require or imply convexity of an arbitrary un-factored ambient minimizer.

**Internal check:** Reflections independently verified the exact cubic, drift identity, and pressure-endpoint rigidity.

### Equality in the budget (not only at endpoint pressure)

If the first inequality (44.1) is an equality, the summed scalar R27 inequality is tight. In the eigenbasis of \(T=E x\nu^\top\succ0\), each nonnegative summand is \(Q((x\cdot e_i)\nu-t_i e_i)/t_i\). This follows by \(L(x\nu^\top)=2A+b\nu\nu^\top\) and \(EA=T-bE\nu\nu^\top\); it is also the centered-vector test in G029. Thus every entry of \(B=x\nu^\top-T\) is an even mean-zero null direction of the quadratic form, and polarization shows \(L B=C\) for a constant matrix \(C\), where \(L=D_\gamma+1+q\). Contract in the normal direction:
\[
T^{-1}(bI-C)\nu=(1+q)\nu .
\]
The spectrum of the constant matrix is finite, so \(q\) is constant on the connected boundary. Dilation stability gives \(q\le1-b/U<1\). Now \(D_\gamma u=(1-q)u-b\), and the minimum and maximum principles give \(u=b/(1-q)\) everywhere. A compact convex body with constant support is the centered round ball. Conversely at a round sphere the right and left sides of the first inequality (44.1) agree only at the sharp endpoint, because \(e=S=0\). This adds no assertion about actual global minimizers away from the cap.
