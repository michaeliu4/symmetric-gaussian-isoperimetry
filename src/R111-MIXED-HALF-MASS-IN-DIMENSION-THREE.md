# R111. A self-contained mixed-monotonicity bound at half mass in dimension three

**Claim.** Let E in \(\mathbb R^3\) be invariant under the three coordinate reflections, monotone in each absolute coordinate, decreasing in two and increasing in one (or the complement of such a set), with Gaussian probability \(1/2\). Then in the probability normalization,
\[
                         P_\gamma(E)\ \ge\ .578875\ >\ J_3(1/2).
\]
Independence of one or more coordinates is permitted. This is the mixed-sign step only; neither arbitrary sets nor other volumes are claimed here. This note assembles R17–22, including the Variations V29 §1 replacement for the old R20, and simplifies the nonpositive-pressure exclusion. It uses Milman's planar oval instability but no projective classification or prior comparison of the dimension-free profile.

Write \(\phi,\Phi\) for the standard normal density and distribution function. The interior strip and interior disk profiles are
\[
 J_1(v)=2\phi(\Phi^{-1}((1+v)/2)),\qquad
 J_2(v)=(1-v)\sqrt{-2\log(1-v)}.
\]
More generally \(J_k\) is the boundary density at the v-quantile of a chi random variable with k degrees of freedom. Statements about monotone representatives are modulo null sets; infinite perimeter needs no argument.

## 1. A planar comparison for coordinate down-sets

The exact perimeter minimum at mass \(v\in(0,1)\) among unconditional planar down-sets is \(\min(J_1(v),J_2(v))\). It is essential here not to introduce exterior disks at small v.

In the open positive quadrant write \(t=x-y\), with x-coordinate on the outer contour given by \(u(t)\ge\max(t,0)\). The interior of the set there is \(\max(t,0)<x<u(t)\); moving either coordinate shows equivalence to \(0\le u'\le1\) almost everywhere with u locally Lipschitz. Indeed the initial segment on one diagonal bounds the next by horizontal or vertical translation, and the same comparison recovers coordinate monotonicity. The active interval \(I=\{u>\max(t,0)\}\) contains zero and has possibly infinite endpoints. With \(v=u'\), \(F(v)=\sqrt{v^2+(1-v)^2}\), \(\rho(t,s)=4\phi(s)\phi(s-t)\), one has
\[
 P=\int_I\rho(t,u)F(v)\,dt,\qquad
 V=\int_\mathbb R\int_{\max(t,0)}^{u(t)}\rho(t,s)\,ds\,dt .
\]
The reflected traces agree across the axes. A minimizing contour exists by local uniform compactness, Gaussian tightness and perimeter lower semicontinuity: u(0) is bounded at fixed mass less than one by inclusion of the square of side u(0). Simultaneous dilation has positive volume derivative (the flux of position against the outer normal is positive on the active curve), with differentiation justified by Gaussian decay along the Lipschitz graph. Hence there is a fixed \(\lambda\) such that the derivative of \(P-\lambda V\) is nonnegative for each admissible one-sided variation used below: correct the volume by exact dilation and use the implicit function theorem.

We give the slope argument also used in §3. On an active compact interval [a,b], replacing v infinitesimally toward any measurable slope w in [0,1] with the same integral gives
\[
 \int_a^b(\rho F'(v)+M)(w-v)\,dt\ \ge0,\quad
 M(s)=\int_s^b(\rho_u F(v)-\lambda\rho)\,dt .
\]
If the slope is not identically one endpoint, transfer between subsets on which the donor has slope bounded away from 0 and recipient is bounded away from 1. Thus the essential supremum of the coefficient on \(\{v>0\}\) is at most its essential infimum on \(\{v<1\}\). For any threshold k between them write \(S=(k-M)/\rho\). Then \(v=(F')^{-1}(\operatorname{clip}_{[-1,1]}S)\), so v is locally Lipschitz by \(F''=1/F^3\). The system for u and S given by this rule and differentiation of S is locally Lipschitz; on any interval containing a strict slope the threshold is unique.

In arclength \(\ell\), let the tangent be \((\cos\theta,-\sin\theta)\), normal \((\sin\theta,\cos\theta)\). On each strict arc,
\[
 \dot\theta=\lambda+x\sin\theta+y\cos\theta,\quad
 \ddot\theta=(x\cos\theta-y\sin\theta)\dot\theta .
\]
Thus the curvature is a constant times \(e^{(x^2+y^2)/2}\). Any nonzero-curvature strict arc has finite length. At a vertical line \(x=X\), the control variable obeys \(S'=-X-\lambda-y(S+1)\) in t, with \(S=-1\) at contact. Nonzero contact derivative forces a vertical facet on one side extending all the way to the corresponding end, since the linear equation cannot return to the threshold (enlarge [a,b] to any desired interior point). If \(\dot\theta>0\) it runs to \(y=0\), and moving x outward near zero by a nonnegative increment decreasing in y strictly lowers the corrected cost: the first variation coefficient on the facet is \(-X-\lambda<0\) times the density. If \(\dot\theta<0\), the facet extends to infinity; shrink x near infinity by a negative increment decreasing in y. In either case taper to zero before the contact, with a constant displacement near the free end. Zero contact derivative would give the same local solution as the coordinate line by uniqueness, impossible next to a strict arc. Horizontal facets are identical by exchanging coordinates.

Any strict arc therefore fills the active interval. An inclined straight segment has finite length in the quadrant as well. At a free endpoint \(y=0\), shift x inward by a constant near the endpoint and taper to zero on the strict arc. This preserves the order if the terminal tangent is not vertical and gives strictly negative endpoint variation \(-\rho\cos\theta\) for unit shift. The interior variation vanishes by stationarity. Hence the tangent is vertical there; by exchange, horizontal at \(x=0\). This excludes the straight segment. Otherwise the arc has strictly positive curvature and reflects smoothly by ODE uniqueness. A noncircular oval is unstable within the unconditional class by [E. Milman, arXiv:2611.12456v1, Theorem 1.3(ii), Lemma 4.3 and §6](https://arxiv.org/html/2611.12456v1). The exactly volume-corrected smooth small deformation with negative second variation preserves strict convexity, hence the coordinate down-set condition. What remains is a disk, or if no strict slope occurs, a strip. Both are admissible.

## 2. Rotation at a controlled cost

By complementing and permuting, take E increasing in \(|z|\), decreasing in both absolute horizontal coordinates. Its horizontal mass \(v(z)\) is nondecreasing on \(z>0\) and has mean \(1/2\) for \(2\phi(z)dz\). Slicing and projection of the Gaussian perimeter vector give
\[
 P_\gamma(E)\ge \int_0^\infty 2\phi(z)\sqrt{\min(J_1(v),J_2(v))^2+v'^2}\,dz+
 \int_0^\infty 2\phi(z)\,d|D^s v|.
\]
In detail push the pair (horizontal normal magnitude, signed vertical normal component) against the perimeter measure to the z-axis. Its total variation is bounded by perimeter, and the two components are the horizontal perimeter density by slicing and the signed vertical derivative by testing, with Gaussian weight and up to orientation. Reflection adds no jump on the plane \(z=0\). For the increasing disk tube with \(r=\sqrt{-2\log(1-v)}\) the same formula with \(J_2\) is exact: the meridian length element becomes \(\sqrt{J_2(v)^2dz^2+dv^2}\), including jump segments and singular continuous parts. To see this, parametrize the completed monotone graph by \(z+v\) and apply the ordinary Lipschitz length formula on \(0<v<1\) first trimmed away from 0 and 1; exhaust the open interval. Initial or final constant portions at 0 or 1 carry no charge.

Let \(P_{\rm rad}\) denote the minimum at half mass in this increasing disk-tube class. The integrand loss is at most \((J_2-J_1)_+\), zero up to \(v=2/3\) and at most .0095 everywhere. Since \(v>2/3\) has half-Gaussian probability at most \(3/4\),
\[
                         P_\gamma(E)\ge P_{\rm rad}-.007125.
\]
Here are scalar details. Put \(v=1-e^{-r^2/2}\), \(y=\Phi^{-1}((1+v)/2)\), \(D=J_2-J_1\). Then \(D'=y-(r-1/r)\) in v, with sign of \(G(r)=2(1-\Phi(r-1/r))-e^{-r^2/2}\). It is positive through \(r=1\); thereafter \(G'\) has the sign of \(r\exp(1/(2r^2)-1)/(1+1/r^2)-\sqrt{2/\pi}\), strictly increasing by logarithmic differentiation. As \(G\to0\), \(G(1.96)>.0006\), \(G(1.98)<-.0005\), there is just one maximum of D. At 1.5 one has \(v>.67,\ D<-.004\). On [1.96,1.98] one has \(1.452<y<1.473,\ |D'|<.024\) and v-range length below .006. At 1.96, \(y<1.4521,\ D<.0092\), proving the claim. These and subsequent elementary exponential brackets follow by integrating the two adjacent Taylor bounds of degrees 25 and 26 for \(e^{-x}\) (reciprocate for positive exponents), with \(3.14159<\pi<3.14160\); logarithmic bounds can be compared by exponentiation.

## 3. The constrained meridian is an entire growing neck unless a coordinate ray

The class is closed under subsequential Gaussian \(L^1\) convergence at fixed mass by Helly applied to v. Hence a minimizer exists. Parametrize the completed contour by \(t=z+r,\ u(t)=r,\ z=t-u(t)\), with \(u(0)=0,\ 0\le u'\le1\), including initial axis segments. The active interval \(I=\{r,z>0\}\) persists to infinity after entry. In the notation of §1 the weight becomes
\[
 \rho(t,u)=2\phi(t-u)u e^{-u^2/2},\quad
 P=\int_I\rho(t,u)F(u')\,dt,\quad V=\int_0^\infty\int_0^{u(t)}\rho(t,s)\,ds\,dt.
\]
An initial segment \(z=0\) is free since the reflected traces agree. A sole horizontal or vertical ray gives respectively the half disk cylinder or the two z-tails, with perimeters \(\sqrt{2\log 2}/2>.588\) and \(J_1(1/2)>.63\).

Otherwise horizontal-space dilation \(r\mapsto e^s r\) has positive volume derivative \(\int_I \rho r\,dz\). In fact \(dz=(1-u')dt\), and it vanishes only for a sole vertical ray. The dilation derivatives of perimeter and volume are integrable since \(z^2+r^2\ge t^2/2\) and the contour has length at most dt. Apply the multiplier and slope argument of §1 verbatim on compact active intervals. Thus the angle of the tangent \((\cos\theta,\sin\theta)\) is locally Lipschitz there. On strict arcs \(0<\theta<\pi/2\) the outward normal is \((-\sin\theta,\cos\theta)\) in \((z,r)\), and
\[
 \dot\theta=(1/r-r)\cos\theta+z\sin\theta-\lambda .
\]
To check the constraint faces explicitly, \(S'=(\rho_uF-\lambda\rho-S(\rho_t+\rho_u u'))/\rho\). On vertical \(z=Z\) this is \(Z-\lambda+(r-1/r)(S-1)\); on horizontal \(r=R\) it is \(1/R-R-\lambda+z(S+1)\). At a strict-arc endpoint at the vertical threshold \(S=1\), nonzero derivative forces a vertical facet continuing to the extreme end on one side by the linear equation. If right, \(Z-\lambda>0\); increase Z toward the far end, with displacement nondecreasing in r and constant eventually. If left, \(Z-\lambda<0\); decrease Z toward the initial end, constant near \(r=0\). The corrected first variation is the integral of the displacement times \(\rho(-Z+\lambda)\) in dr, strictly negative. At the horizontal threshold \(S=-1\), the analogous signs are \(1/R-R-\lambda<0\) on a right facet, \(>0\) on a left facet. Increase R toward the far end in the first case, decrease it toward the initial end in the second. The coefficient in dz is \(\rho(1/R-R-\lambda)\). In all cases taper to zero strictly before the junction. Initial motion adjusts only the matching free axis segment in addition to the facet; near infinity all displacement derivatives are integrable. Zero contact derivative gives the coordinate-line solution through the same data, precluding a strict arc by uniqueness in the locally Lipschitz clipped system. This also rules out an isolated tangency. By connectedness the non-coordinate case is a single strictly increasing smooth graph, as long as both coordinates are positive and finite.

Put \(p=r'(z)>0,\ w=\sqrt{1+p^2},\ B=(\arctan p)'\), primes now denoting z derivatives. The system gives
\[
 B=1/r-r+zp-\lambda w,\qquad
 B'=(z-\lambda p/w)w^2B-p/r^2.                                    \tag{111.1}
\]
One has \(B>0\): once nonpositive it becomes strictly negative and stays so. A finite end would require \(r\to\infty\), impossible with p decreasing. On an infinite end its negative magnitude would grow at least as \(e^{(z-|\lambda|)^2/2}\) up to a positive constant on a late tail, contradicting bounded angle. Nor is any finite vertical escape possible with \(B>0\). For such an end \(z\uparrow Z,\ r\to\infty\), the inverse derivative \(z_r>0\) decreases integrably, so \(r z_r\to0\). Its equation
\[
 z_{rr}=(1+z_r^2)\big((r-1/r)z_r-z+\lambda\sqrt{1+z_r^2}\big)
\]
forces \(z_{rr}\to -Z+\lambda\), impossible unless \(Z=\lambda\), and then the right side is strictly positive for \(r>1\), again impossible.

If the initial radius were zero at height \(z_0\ge0\), p increasing would give \(r(z)\le C(z-z_0)\) there. The first equation would yield \(B\ge1/(2C(z-z_0))\) near entry, contradicting bounded angle. Thus \(z_0=0,\ m=r(0)>0\). The increasing tangent angle has a right limit below \(\pi/2\). If this were positive, a displacement of the initial radius constant near 0, tapered on a strict compact subarc, has free endpoint coefficient \(-\rho(m,m)\sin\theta(0)<0\) for increasing radius, impossible. Thus \(p(0)=0\), and smooth even extension follows by ODE uniqueness. One has \(B(0)>0\), since zero would give the constant solution.

## 4. Positive pressure and squared-radius convexity

The two principal curvatures are \(1/(rw)\) and \(-B/w\), so
\[
 H=(1/r-B)/w=\lambda+(r-zp)/w,\qquad
 H'=-(z+rp)B/w.
\]
For \(z>|\lambda|\), solving the linear equation for B backward along the graph gives \(B<\int_z^\infty p/r^2=1/r(z)\). One may use upper endpoints tending to infinity with \(B\to0\) since the positive B has bounded integral. Therefore \(H>0\) everywhere by monotonicity, \(H\to0\), and \(B<1/r\) throughout. Here \(r\to\infty\) by increasing p.

Define \(a=rp/z,\ c=r^2-zrp,\ G=r^2(1+p^2)\). Then
\[
 z a'=(1+p^2)\mathcal N,\qquad
 \mathcal N=1-c-ac/G-\lambda\sqrt G,\qquad c'=-z^2a'.
\]
At a positive critical point of a,
\[
 \mathcal N'=(G'/G)D,\qquad D=1-c-\tfrac32\lambda\sqrt G
               =ac/G-\tfrac12\lambda\sqrt G
\]
(the final equality is at critical points only). At zero \(a_0=1-m^2-\lambda m>0\);
if \(a=a_0+\alpha z^2+O(z^4)\), then
\(3\alpha=D(0)a_0(1+a_0)/m^2\) by the expansions \(c=m^2+O(z^4)\), \(G=m^2+a_0(1+a_0)z^2+O(z^4)\).

If \(\lambda\le0\) then \(c=rw(H-\lambda)>0\); also \(D(0)>0\), and every positive critical point of a has \(D>0\), hence \(a''>0\) since \(G'>0\). Therefore a increases strictly and c decreases. But \(r/z\) decreases and \(a<(r/z)^2\), making a bounded at infinity. Since \(G\to\infty,\ 0<c\le m^2\), the quantity \(\mathcal N\) is eventually bounded below by a positive constant (if \(\lambda=0\), use \(m^2<1\) from \(a_0>0\)). This contradicts boundedness by integrating \(za'\). Consequently \(\lambda>0\), in particular \(m<1\).

On any component of \(a'<0\), D decreases strictly. The left endpoint would have \(D\le0\) by the above critical-point test or expansion at zero; any finite right endpoint would have \(D\ge0\), impossible. An unbounded component is excluded since c increases on it while \(c=rw(H-\lambda)\to-\infty\). Thus \(a\) is nondecreasing: \(r(z)^2\) is convex in \(z^2\), in particular \(r^2\ge m^2+a_0z^2\).

## 5. Small waist \(m\le1/2\) cannot have \(P<.586\)

Assume \(P=P_{\rm rad}<.586\). The following pressure bound is the Variations V29 §1 argument. Every interior point lies at distance s along the inward normal from a nearest boundary point, where \(1-s\kappa_i\ge0\) by the second derivative test. Including the Gaussian density ratio, the Jacobian there satisfies
\[
 e^{s\langle X,\nu\rangle-s^2/2}\prod_i(1-s\kappa_i)
 \le e^{-\lambda s-s^2/2}.
\]
The area formula on countably many compact charts of the normal map, restricted to the measurable nearest-point domain and allowing overlaps, gives
\[
 1/2\le P M(\lambda),\qquad M(\lambda)=\int_0^\infty e^{-\lambda s-s^2/2}\,ds .
\]
Since \(M(.55)=e^{.55^2/2}(\sqrt{\pi/2}-\int_0^{.55} e^{-s^2/2}\,ds)<.850<.5/.586\), one gets \(\lambda<.55\). In particular \(a_0\ge .475\) for the small waists.

Put \(q=e^{-r^2/2}, C=\int_\mathbb R\phi q=1/2,\ W=C e^{m^2/2}, A=W^{-2}-1\). By §4 one has \(A\ge a_0\). The log density ratio of \(\mu=\phi q\,dz/C\) to the Gaussian of variance \(W^2\) is \((m^2+A z^2-r^2)/2\), concave in \(z^2\) and zero at the origin. Since total masses agree, it is nonnegative on an initial interval and nonpositive on its complement, allowing equality throughout. Hence every bounded decreasing function of \(|z|\) has at least as high an integral under \(\mu\) as under that Gaussian.

With \(D=\sqrt{m^2+(a_0+A^2)z^2}\), use the unit vector \((\sqrt{m^2+a_0z^2},Az)/D\) against \((r,rp)\). Integration by parts using \(-q'=qrp\) yields
\[
 P/C\ge E_\mu\left[(m^2+(a_0-A)z^2)/D+A m^2/D^3\right]
       \ge E_{Z\sim N(0,W^2)} D(Z).
\]
Indeed the bracket is decreasing in \(|z|\), so the second inequality follows by truncation and reverse Gaussian integration by parts. All terms are integrable by Gaussian decay and q has finite variation.

For \(x=m^2\), squaring gives
\[
 P^2\ge B F(x/(4B)),\qquad B=e^{-x}-.5+(1+a_0)e^x/16,\quad
 F(s)=\left(E_{Z\sim N(0,1)}\sqrt{Z^2+s}\right)^2 .
\]
The function F is concave by taking independent copies and using concavity of the geometric mean. One has \(F(0)=2/\pi>7/11,\ F(1/6)>7/11+1.46/6\). For the second estimate split \(|Z|\) at .3, .7, 1.3. Lower bounds on masses and unnormalized first moments are
\[
 (.2358,.2802,.2903,.1935),\qquad(.0351,.1382,.2817,.3427).
\]
These follow by the Taylor estimates of §2, using the exact exponential first moments. By the triangle inequality the sum of square roots of squared first moments plus squared masses divided by six is a lower bound for \(E\sqrt{Z^2+1/6}\); it exceeds .939.

Now \(B\ge B_0=e^{-x}-.5+1.475 e^x/16\), \(B_0'\le-.65\), \(B_0(.25)>.3971\), and \(x/(4B)<1/6\). Concavity on \([0,1/6]\) gives
\[
 P^2\ \ge\ (7/11)B_0+1.46x/4\ \ge\ (7/11)(.3971)+1.46/16\ >\ .586^2,
\]
the desired contradiction.

## 6. Larger waist \(1/2\le m<1\) is impossible at half mass

In the inverse graph \(z=z(r)\), put \(s^2=r^2-m^2\). The following exact identity compares axial translations and rotations:
\[
 \int_m^\infty (1-r^2)e^{-(r^2+z^2)/2}F\,dr=0,\qquad F=(p+z/r)/w.
\]
Indeed for \(L=\Delta_\Sigma-X^\top\cdot\nabla_\Sigma+1+|\mathrm{II}|^2\), the axial translation normal \(-p/w\) has eigenvalue 1. A rotation mixing that axis with a horizontal direction has normal \((z+rp)\cos\theta/w\), now using \(\theta\) as azimuth, with eigenvalue 0. Both follow by linearizing \(H-X\cdot\nu\). Hence the mode-zero operator applied to the latter amplitude alone gives \(1/r^2\) times the amplitude. Pair with the translation mode on the positive half using meridian measure \(rw e^{-(r^2+z^2)/2}dz\); both functions vanish at the waist. Subtract and use \(dr=p\,dz\). Cutoffs are legitimate since §4 gives \(|\mathrm{II}|\le\sqrt2/m\), these functions and their gradients grow at most linearly, and all Gaussian moments of area are finite by splitting \(w\le1+p\), integrating respectively in z and r.

For \(r\le1\), \(F\le\sqrt{1+z^2/r^2}\); maximizing the product with \(e^{-z^2/2}\) gives \(e^{-(1-r^2)/2}/r\). Thus the positive contribution divided by \(e^{-1/2}\) is at most
\[
                         U(m)=-\log m-(1-m^2)/2.
\]
For \(r\ge1\), §4 gives \(p\ge s^2/(rz)\) by the tangent slope of \(r^2\) as a function of \(z^2\). The minimum of \(F\) on that half-ray of p values is at the lower endpoint or infinity, so \(F\ge1\) when \(r^2\ge2m^2\) by squaring.

The chord inequality from §4 gives \(r(t)^2\le m^2+s^2 t^2/z^2\) for \(0\le t\le z\). For \(\alpha(t)=\Pr(|N(0,1)|\le t)\) one obtains
\[
 1/2=\int_\mathbb R\phi(t)e^{-r(t)^2/2}\,dt
 \ge e^{-m^2/2}z\,\alpha(\sqrt{s^2+z^2})/\sqrt{s^2+z^2}.
\]
The square contains the disk, so \(\alpha(t)^2\ge1-e^{-t^2/2}\). Squaring, rearranging and using \(z^2 e^{-z^2/2}\le2/e\) yields
\[
 z^2\le k(r^2-m^2)+(2/e)(1+k)e^{-(r^2-m^2)/2},
 \qquad k=1/(4e^{-m^2}-1).
\]

On an interval \(l\le m\le h\), put \(K=1/(4e^{-h^2}-1),\ A=1+K\). Then
\[
 e^{-z^2/2}\ge e^{-K(1-l^2)/2}e^{-K(r^2-1)/2}
                 \exp(-A e^{-1-(r^2-h^2)/2}) \qquad (r\ge1).
\]
When \(h\le.7\), use \(F\ge1\) and \(e^{-v}\ge1-v\) on the last exponential. The integral \(I(a)=\int_1^\infty(r^2-1)e^{-a(r^2-1)/2}\,dr\) satisfies
\[
 2(a+1)/(a^2(a+3))\le I(a)\le 2/(a(a+1)),\quad a\ge1.
\]
In fact \(aI=1-(a-1)M\) with M the same integral omitting \(r^2-1\), and \(1/(a+1)\le M\le(a+2)/(a(a+3))\) by integrating the nonnegative powers \((r-1)^2,(r-1)^3\) against that density. Thus the magnitude of the negative contribution divided by \(e^{-1/2}\) is at least
\[
 e^{-K(1-l^2)/2}
 \left[\frac{2(A+1)}{A^2(A+3)}
 -A e^{-1-(1-h^2)/2}\frac{2}{(A+1)(A+2)}\right].
\]
For intervals \([.5,.55],[.55,.62],[.62,.7]\) this exceeds .328, .292, .246 respectively whereas \(U(l)\) is below .319, .250, .171.

When \(h\le1\) integrate only over \(r\ge\sqrt2\) where \(F\ge1\), using the last exponential at \(\sqrt2\). Integration by parts and \(\int_{\sqrt2}^\infty e^{-A(r^2-2)/2}\,dr\le1/(\sqrt2 A)\) give a lower bound
\[
 \exp(-A/2-K(1-l^2)/2-A e^{-1-(2-h^2)/2})\frac{A+1}{\sqrt2 A^2}.
\]
On \([.7,.8],[.8,.9],[.9,1]\) this exceeds .122, .071, .025 respectively, whereas \(U(l)\) is below .102, .044, .011. All are elementary rational-slack comparisons using §2. Thus the negative contribution dominates, contradicting the rotational identity.

Together §§3–6 give \(P_{\rm rad}\ge.586\); §2 proves the claim since \(J_3(.5)<.57835\) by bracketing the chi-three median in \((1.53817,1.53818)\) using §2.
