# G52. Neither marginal cylinder radius is a local minimum

Together with G49–51, this classifies the **local** minimizing behavior of round cylinders among origin-symmetric BV sets of prescribed Gaussian mass, \(n\ge2\). For rank \(1\) every radius gives a quadratic local minimum modulo rotations. For rank \(k\ge2\) the precise range is
\[
        \rho^2<k+1,\qquad \rho^2>k-1\quad\text{if }k<n.
\]
At either endpoint with the corresponding modes present there are arbitrarily close competitors with **strictly smaller** perimeter. The strict-threshold second variation and the ball theorem of La Manna are inherited. This computation is an analytic check of the borderline, not a priority claim.

Write \(d=k-1,\ m=F_k(\rho),\ J=f_k\circ F_k^{-1},\ f=J(m)\), and \(R=F_k^{-1}\). Given a small mean-zero even variation \(w(\theta,y)\) of the **radial mass**, take the set \(r<R(m+w)\). Its mass is exactly \(m\) and its perimeter equals
\[
 \int \sqrt{J(m+w)^2+R(m+w)^{-2}|\nabla_\theta w|^2+|\nabla_y w|^2}\,d\mu.
\]
The distance in Gaussian measure to the reference cylinder is \(\int|w|d\mu\). For a one-factor perturbation \(w=\varepsilon Z\) with either angular dependence only or free Gaussian dependence only, put respectively \(B(v)=R(v)^{-2}\) or \(B(v)=1\), and \(H(v)=B(v)/J(v)\). At \(v=m\) the Taylor coefficients of orders two, three and four after subtracting \(f\) are
\[
 \begin{aligned}
 C_2&=\tfrac12[J'' E Z^2+H E|\nabla Z|^2],\\
 C_3&=J''' E Z^3/6+H'E[Z|\nabla Z|^2]/2,\\
 C_4&=J'''' E Z^4/24+H'' E[Z^2|\nabla Z|^2]/4
                  -B^2 E|\nabla Z|^4/(8 f^3).
 \end{aligned}
\]
Here angular gradients refer to the unit sphere. Indeed expand the square root first in the squared gradient. Let \(a=1+d/\rho^2,\ \lambda=d/\rho-\rho\). Differentiating in mass, i.e. \(f^{-1}\partial_\rho\), gives
\[
 J'=\lambda,\quad J''=-a/f,\quad J'''=(2d/\rho^3+a\lambda)/f^2.
\]

**Upper endpoint.** Use a degree-two spherical harmonic \(Z\), with \(E|\nabla Z|^2=2k E Z^2\). Then \(C_2=(k+1-\rho^2)E Z^2/(2\rho^2 f)\), negative above the threshold. At \(\rho^2=k+1\) we have \(\lambda=-2/\rho,\ H'=0,\ J'''=-2/(\rho f^2)\). For \(k\ge3\), \(Z=\theta_1^2-1/k\) has
\[
 E Z^3=8(k-1)(k-2)/(k^3(k+2)(k+4))>0
\]
by the elementary sphere moments. Hence \(C_3<0\).

For \(k=2\), take \(Z=\cos(2\theta)\), with \(E Z^3=0,\ E Z^4=3/8,\ E[Z^2|\nabla Z|^2]=1/2,\ E|\nabla Z|^4=6\). At \(\rho=\sqrt3\), \(H''=2/(3 f^3)\) and \(J''''=-14/(3 f^3)\). For example the latter follows by differentiating \(2d/\rho^3+a\lambda\) and subtracting twice \(\lambda(2d/\rho^3+a\lambda)\) before dividing by \(f^3\). Consequently
\[
                      C_4=-7/(96 f^3)<0 .
\]

**Lower endpoint with a free coordinate.** Use \(Z=1-y_1^2\) in the Gaussian factor, which has \(E|\nabla Z|^2=2 E Z^2,\ E Z^3=-8\). Then \(C_2=(1-d/\rho^2) E Z^2/(2 f)\), negative below the threshold. At \(\rho^2=d>0\), \(\lambda=0,\ H'=0,\ J'''=2/(\rho f^2)\), so \(C_3=-8/(3\rho f^2)<0\).

To implement this latter perturbation take \(\varepsilon>0\), multiply \(Z\) by a smooth even cutoff equal to one up to \(|y_1|=\varepsilon^{-1/4}\), zero beyond twice that radius, with derivative bounded by \(C\varepsilon^{1/4}\), and subtract its Gaussian mean. All displayed moments of the truncated \(Z\) and gradient differ by less than any fixed power of \(\varepsilon\) by Gaussian tails. The mass perturbation is uniformly \(O(\sqrt\varepsilon)\), its gradient uniformly \(O(\varepsilon^{3/4})\), and all required finite moments of the unscaled profiles and their gradients are uniformly bounded. Taylor's integrated remainder after the cubic is \(O(\varepsilon^4)\). This ensures the mass coordinate stays in \((0,1)\) and proves strict instability by genuine symmetric same-mass competitors.


Audit: the third spherical moment, the dimension-two quartic coefficient, normal and free thresholds, and the bounded Gaussian truncation and integrated remainder were separately checked. This is a local instability classification for round cylinders, not a claim that all minimizers must be round.
