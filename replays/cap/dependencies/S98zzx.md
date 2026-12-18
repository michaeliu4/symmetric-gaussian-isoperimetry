# S98zzx. A signed Jacobi diamond links the angular projection to the reverse exterior tangent

**Scope.** Use V117's smooth compact centrally symmetric convex stationary core and ordinary even stability. No spare line, curvature cap, or numerical parameter table is needed in this note. Write \(A=d\nu_{\rm geo}\), \(u=x\cdot\nu_{\rm geo}\), \(\operatorname{tr}A=u-b,\ b>0,\ a=(Eu)^{-1},\ p=au,\ B=ab,\ q=|A|^2,\ \Lambda=1-B-Eq=b^2L,\ bT=E\operatorname{tr}A(A-a\Pi)^2\). Here \(\Pi\) is tangent projection; E uses Gaussian surface probability. For \(q>0\) put \(\theta=\operatorname{tr}A^3/q,\ \Gamma=A^2-\theta A\); use zero values if \(q=0\), so that \(\Gamma:A=0\). The homogeneous function \(\theta\) is Lipschitz on bounded curvature ranges including zero. Set
\[
 V_A=E|A-a\Pi|^2,\quad z=E|\Gamma|^2/b^2,\quad
 D_*=V_A+\Lambda,\quad R=E[\Gamma:(A-a\Pi)]/b .
\]
Let
\[
 \mathcal Q(f,g)=E(\nabla f\cdot\nabla g-(1+q)fg),\qquad
 J(f,g)=\mathcal Q(f,g)+2Efg-B\,Ef\,Eg,\qquad
 j=J(\theta,\theta)/b^2 .
\]

For \(0\le\nu\le1\), define the signed linear exterior price
\[
 \Psi=\frac1b E[(\theta-a)(1+\nu(q-1))].
\]
Then the usual price based on \(\sqrt{V_A z}+\tfrac b2\sqrt{Lj}\) admits the following simultaneous replacement:
\[
 \boxed{\quad \Psi\le \nu T+
 \frac{1-\nu}{1-B}\left[\frac43\left(\sqrt{V_A z}+
                              \frac b4\sqrt{L j}\right)
                   -\frac{T-B L}{3}\right]
 -\frac{1-\nu B}{1-B}\,B L .\quad}                                    \tag{X.1}
\]
Here \(1-B=aE\operatorname{tr}A>0\). This is a bound on the linear tangent term; the tangent remainders, base-radius term, and reverse slope price must all be checked as before. It is not by itself a rank or pressure exclusion.

## 1. Use both orthogonal parts of the Jacobi form

Write \(f^\circ=f-p Ef\). Since \((\mathscr D+1+q)p=2p-B\) with \(\mathscr D\) the negative-semidefinite drift, V117 gives
\[
 J(f,g)=\mathcal Q(f^\circ,g^\circ)+2E f^\circ g^\circ,\qquad J(1,1)=\Lambda .
\]
Set
\[
 D=E(\theta^\circ(1-p))/b^2,\quad
 Z=-\mathcal Q(\theta^\circ,1-p)/b^2,\qquad
 w=\operatorname{Var}(p) E\theta/b^2\ge0.
\]
Cauchy on the two positive forms, or a sign flip on either component of their orthogonal sum, gives the diamond
\[
                            |Z|+2|D|\le\sqrt{Lj}.                         \tag{X.2}
\]
Thus \(J(\theta,1)=b^2(2D-Z)\), \(E\theta(1-p)=b^2(D-w)\). The exact signed Gauss identity of V117 now reads
\[
                          T=R+B L+b(Z-D-w) :                              \tag{X.3}
\]
indeed \(b(T-R)=E(\theta-a)(q-p+B)\), and \(E(q-p+B)=-\Lambda\).
On the other hand \(E q\theta=a(1-B)+bT-2a\Lambda\), so
\[
 \Psi=\frac{(1-\nu B)T+(1-\nu)b(2D-Z)-(2-\nu-\nu B)B L}{1-B}
      =\nu T+\frac{1-\nu}{1-B}[R+b(D-w)]-\frac{1-\nu B}{1-B}B L .
\]
The last bracket is exactly
\[
 R+b(D-w)=(1+\lambda)R-\lambda(T-B L)
        +b[\lambda Z+(1-\lambda)D-(1+\lambda)w]
\]
for every \(\lambda\ge0\). Therefore its upper bound uses
\(\max(\lambda,|1-\lambda|/2)\sqrt{Lj}\), not the sum of the two individual costs. At \(\lambda=1/3\) both coefficients coincide after the diamond weighting, giving (X.1) by \(R\le\sqrt{V_A z}\). At \(\lambda=0\) one recovers the older signed price. Either may be used; the gain from the new one is exactly \((T-BL-\sqrt{V_Az}+b\sqrt{Lj}/2)/3\) inside the bracket.

## 2. Interface with the quadratic comparisons

For example suppose the S98zza (A.2) construction is available, \(T>0,\ \ell=L/T\le l,\ b_0\le b\le P,\ B\le B_+\). Write \(r\in[0,1]\) for its gradient parameter; let \(Z_0(r),\lambda_0,\mu_+\) be valid upper inputs, so that at \(\eta=1/4\)
\[
 \sqrt{V_A z}+\tfrac b4\sqrt{Lj}\le
 \frac{V_A}{6.4\tau}+
 \left[\frac{\tau Z_0(r)}2+
          \frac{P^2\ell}{16\tau(2-1.25P)}+
          \frac{P\mu_+\lambda_0 r}{4}\right]T .
\]
Then
\[
 \Psi\le \nu T+\frac{1-\nu}{1-B_+}
 \left[\frac{4D_*}{3\cdot6.4\tau}+\widehat P(r)T\right]
 -\frac{b_0^2 L}{2},                                                     \tag{X.4}
\]
where \(a\ge b/2\) is used for the final negative term and
\[
 \widehat P(r)=\frac43\left[
 \frac{\tau Z_0(r)}2+\frac{P^2\ell}{16\tau(2-1.25P)}
            -\frac{b_0^2\ell}{6.4\tau}+
            \frac{P\mu_+\lambda_0 r}{4}\right]
  -\frac{(1-B_+)(1-B_+l)}3 .
\]
Here \(B_+l<1\) suffices. We increase \(1/(1-B)\) only on the positive paired price, and lower it to 1 on the negative \(-(T-BL)/3\) term. In particular the conclusion is valid even if \(\widehat P(r)<0\). Use a lower endpoint for \(\ell\) in its displayed signed linear terms when their total coefficient is negative, unless a simultaneous positive debit (e.g. a radial remainder proportional to \(\ell\)) has already made their sum increasing. When multiplying by \(f_1\) and using \(C(r)T\le D_*\), first check the intercept at \(T=0\) and then the endpoint \(T=D_*/C(r)\); the affine-in-T test does not require a fixed sign of \(\widehat P(r)\).

