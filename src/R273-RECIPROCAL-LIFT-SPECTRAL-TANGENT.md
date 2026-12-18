# R273. A reciprocal gradient lift with a spectral tangent

**Claim.** Under ordinary even Gaussian stability on a smooth closed centrally symmetric convex stationary boundary of tangent dimension \(d=n-1\ge16\), with \(H=u-b\), \(0<b\le .254\), assume either \(d\le216\) or \((d+2)b^2\le4\). On the odd scalar subspace let \(L=-\Delta+X\cdot\nabla\) be the nonnegative weighted Laplacian, \(X=Y-u\nu,\ u=Y\cdot\nu\) for ambient position Y, and count eigenvalues with multiplicity. Then
\[
                    \boxed{\ \lambda_{n+1}(L)>1+\frac{16}{d+16}\ }.       \tag{273.1}
\]
In particular \(\lambda_{18}>1.50\) for \(n=17\), and the bound applies to all T133 contacts with \(17\le n,\ b\le.254\). Neither a spare line, a curvature bound nor a rank estimate beyond T133 is needed. The constant normal derivative field comes from S98zzv's variable lift after multiplying by a regularized inverse radius, a modification also considered independently by Stability. The key new point is to keep the **convex remainder** of the reciprocal weight to absorb the error of working on the entire low spectral space. It is not legitimate to select a single eigenfunction satisfying the n constraints.

### 1. Choose one field and use the whole low space

Put \(q=|A|^2,\ Q(V)=E[|\nabla^{\rm amb}V|^2-(1+q)|V|^2]\), with normalized Gaussian surface average E. Suppose \(\lambda_{n+1}\le \lambda=1+\sigma,\ \sigma=16/(d+16)\). On the span of the first \(n+1\) odd modes choose \(Ef^2=1\) with \(EV=0\), where
\[
 D=d+6,\qquad \tau=3D/8,\qquad t=|Y|^2,\quad h=(\max(t,\tau))^{-1/2},
 \qquad V=h\nabla f+\tfrac14 f\nu .
\]
The centered components are even, hence \(Q(V)\ge0\). Write \(U=L-I,\ g=(\lambda-L)f,\ e=Efg\ge0\). We claim
\[
 0\le\frac{\sigma-e}{16}
 - E\left[((1-\sigma)h^2-|\nabla h|^2)|\nabla f|^2+h^2\nabla f\cdot\nabla g\right].
                                                                    \tag{273.2}
\]
Indeed by weighted Bochner with \(\operatorname{Ric}_\gamma=I-bA-A^2\) and the normal derivative slot of the tangent field,
\[
 Q(h\nabla f)= E|\nabla h|^2|\nabla f|^2+
 E h^2[\nabla f\cdot\nabla L f+(2A^2+bA-(2+q)I)(\nabla f,\nabla f)].
\]
The sum over components \(Q(f\nu)=EfUf\), and the cross term in \(Q(V)\) is \(-Eh A(\nabla f,\nabla f)\), by applying the operator to \(f\nu\) and using \(\mathscr D\nu=-q\nu\). The combined matrix \(2A^2-qI+(b-1/h)A\) is nonpositive, since \(A^2\preceq qI,\ A^2\preceq HA,\ h^{-1}\ge u\). This proves (273.2). All the multipliers are Lipschitz; equivalently approximate in the first-order forms.

### 2. Use the remainder, then the exact gradient moment

Let \(m=1-\sigma,\ A_0=2m/D-3/D^2,\ B_0=m/D^2-2/D^3>0\). Pointwise
\[
       m h^2-|\nabla h|^2\ge A_0-B_0 t+\frac{3D}{28}(h^2-1/D)^2.            \tag{273.3}
\]
For \(t\ge\tau\) use \(|\nabla h|^2\le t^{-2}\): the exact tangent remainder of \(m/t-1/t^2\) at D is \(((m-2/D)t-1)(1/t-1/D)^2\). Its prefactor is at least \(3mD/8-7/4\ge3D/28\) for \(m\ge1/2,\ D\ge22\). For \(t<\tau\), use \(m/\tau\) on the left and replace t on the right by zero; the prefactor available is \((2mD/3+3)9/25>3D/28\).

Write \(h^2=D^{-1}+(h^2-D^{-1})\) in the mixed term. Complete a square against (273.3); the cost is \(c E|\nabla g|^2\) with \(c=7/(3D)\). Therefore
\[
 0\le \frac{\sigma-e}{16}-A_0(\lambda-e)+B_0 E t|\nabla f|^2
      -D^{-1} E\nabla f\cdot\nabla g+c E|\nabla g|^2 .                     \tag{273.4}
\]
Unlike \(E t f^2\), the weighted **gradient** moment has the exact cancellation
\[
             E t|\nabla f|^2=d+b E u f^2+E t f Uf .                        \tag{273.5}
\]
Indeed \(\mathscr D t/2=d+bu-t\), and integrate the product rule for \(f^2\).

### 3. Compression and reduction to two univariate signs

The compression of multiplication by t on the chosen span differs from \(kI,\ k=d+C/2,\ C=b^2+4\lambda\) by norm at most \(\sqrt{C(d+C/4)}\), as in S98zzv: any unit vector v there satisfies
\[
 |E(t-d)v^2|=|E[bu v^2+2vX\cdot\nabla v]|\le\sqrt{C E t v^2}
\]
by orthogonality of normal and tangent slots. Use \(d+2\le k<d+3.04\) and bound this norm by \(R=(d+15)/3\) (square, using \(C<6.065\) and \(d\ge16\)). Since \(-I\preceq U\preceq\sigma I\) on this same span,
\[
 E(Uf)^2\le \sigma^2+(1-\sigma)e,\qquad
 E t f Uf \le k(\sigma-e)+R\sqrt{\sigma^2+(1-\sigma)e}
 \le(k+R)\sigma-(k-Rd/32)e.
\]
Also \(b E u f^2\le b\sqrt{k+R}\le J\) where \(J=.029(d+32)\) for \(16\le d\le216\), and one may take \(J=5/2\) whenever \(d\ge40,\ (d+2)b^2\le4\), by squaring.

Set
\[
 F=\frac{\sigma}{16}-A_0\lambda+B_0[d+J+(d+3.04+R)\sigma],
 \quad w=1/16-A_0+B_0(d+2-Rd/32),\quad v_0=1/D-c\lambda .
\]
If the spectral weights of f at eigenvalues \(\theta_i\) are \(r_i\ge0\), \(\sum r_i=1\), then (273.4–5) imply
\[
           0\le F-\sum_i r_i(\lambda-\theta_i)
                                    [w+v_0\theta_i+c\theta_i^2].
\]
The bracket is positive, and \(F<0\), a contradiction. Here are the full signs by ordinary expansion, with \(r=d-16\):
\[
\begin{aligned}
672D^3(d+16)^2(w-v_0^2/(4c))
 &=35r^5+3855r^4+160644r^3+3002192r^2+22341120r+26763264,\\
-3000 D^3(d+16)^2 F\quad (J=.029(d+32))
 &=(18908-87r)r^3+1090832r^2+14835648r+17025024.
\end{aligned}
\]
For \(J=5/2\) put \(r'=d-40\); then \(-150D^3(d+16)^2 F=1075r'^3+126904r'^2+4776336r'+55715712\).

By S98zzv §4 one immediate consequence in its notation is the whole-matrix bound
\[
 Z-M(I-S)^{-1}M\preceq(2+d/16)\,(Z-S+bSF^{-1}S),
 \qquad F=M+bS.
\]
This is a spectral and inverse-moment improvement only; it is not a pressure exclusion.