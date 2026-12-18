# B116. Sphere-centered radius and a support-sensitive rank aperture

This is a necessary geometric bound for actual T133 maximizing paired contacts in \(.15\le b\le.20\), not a pressure exclusion. Use V117–119 and R159, in particular \(0<b,\ y=a/b<1,\ B=ab,\ \Lambda=b^2L,\ k\le T\) and \(M=EA\succeq.478 bI\). Write \(d=n-1\) for the number of tangent slots and \(\varepsilon=1-y\). Then
\[
 T<2.811\varepsilon,\qquad
 d a^2<1-B+16.53\varepsilon,\qquad n a^2<1+16.53\varepsilon .
\]
In particular \(y\ge.9927\) implies \(d a^2<1.10\). This sharpens the algebraic support aperture near \(y=1\) without a graph of spectral cases or enumeration. 

## 1. Center the radius at the stationary sphere, not at one

Set \(t=\sqrt{1-B}\), \(s=|A|\) and \(H_*=(s-t)^2(s+t)\) pointwise. The exact V117 Jacobi identities give
\[
 E H_*=-J(s,1)+t\Lambda,\quad
 h_*:=EH_*/b^2\le t L+\sqrt{L(T-k)/(1-B)} .
\]
The second claim follows from \(J(1,1)=\Lambda,\ 0\le J(s,s)\le b^2(T-k)/(1-B)\), the V119 §1 centering, and Cauchy for \(J\). This argument and these identities have no .15 cutoff. Two useful elementary comparisons are
\[
 H_*\ge (s-1)^2(s+1)\quad(s\ge1),\qquad
 s^3\le \tfrac54 t\,s^2+H_*\quad(s\ge0).
\]
For the first differentiate \((s-e)^2(s+e)\) in \(e\in[t,1]\), for the second the difference of right and left is \(t(s-2t)^2/4\).

Thus R159 (159.5) holds unchanged with \(h_*\): its radial cost occurs only for \(s\ge1.09\). Combine (159.1) and (159.5):
\[
 T<2.09(1+b/\omega)\varepsilon
        +b\left[\sqrt{LT/(1-B)}-(2.09/\omega-t)L\right].
\]
Completing the square in \(\sqrt L\), and using \(2.09/\omega-t\ge1.75,\ 1-B\ge.96,\ .657<\omega<.76\), gives
\[
 \left(1-\frac{.20}{4(.96)(1.75)}\right)T
 <2.09(1+.20/.657)\varepsilon.
\]
The quotient is less than \(2.811\). By (159.4) with \(c=1.28\), \(L<2.284\varepsilon\).

## 2. A cubic trace cost gives the rank

Write \(\theta=sx,\ F=A+\theta\nu\nu^\top,\ C=E F,\ \mathcal V=E|F-C|^2\); these are ambient matrices. Define \(W=F/s,\ C_0=C/Es\) and \(Q_0=E s^2|W-C_0|^2\). Use \(|W|^2\le2,\ |C_0|^2\le2\) and \(\langle W,C_0\rangle\ge0\). The V95 ground test of \(s(W-C_0)\), using \(s^3\le(5/4)t q+H_*\), gives
\[
 (2-1.25bt) Q_0\le 3.574 E K+4b EH_* .
\]
Here only the old V93 angular bound is needed: \(E q|\nabla W|^2=E(K+2G+q|\nabla x|^2)\le(1+1.24+4/3)EK\). This also follows from the stronger G170, but does not depend on it. The positive form in V119 gives
\[
 \frac{\sqrt{\operatorname{Var}s}}b
 \le \frac{\sqrt{(T-k)/(1-B)}+(Es)\sqrt L}{\sqrt 2}.
\]
Consequently \(h_*<4.871\varepsilon,\operatorname{Var}s<5.193 b^2\varepsilon,\ Q_0<7.968 b^2\varepsilon\). Minkowski on
\(F-C=s(W-C_0)+(s-Es)C_0\) then gives \(\mathcal V<36.56 b^2\varepsilon\).

Positive semidefiniteness and weighted Jensen give the missing normal-slot bound:
\[
 \theta(\theta-a)^2
 \le \frac{\theta}{q}\sum_i \kappa_i^2(\kappa_i-a)^2
 \le \sum_i \kappa_i(\kappa_i-a)^2
\]
since \(\theta=\sum\kappa_i^3/q\le s\). Thus \(E\operatorname{tr}F(F-aI)^2\le2bT\). Put \(D=F-C\). Cyclicity of trace and \(E D=0\) give the exact decomposition
\[
 E\operatorname{tr}F(F-aI)^2
  = \operatorname{tr}C(C-aI)^2
       + E\operatorname{tr}\big[D^2(F+2C-2aI)\big].
\]
The second term is bounded below by \(-1.044 b\mathcal V\), since \(C\succeq M\succeq.478bI\) and \(a\le b\). It follows that
\[
 |C-aI|^2\le \frac{2T+1.044\mathcal V}{.478}<14.96\varepsilon.
\]
All constants can be checked by squaring positive rational endpoints; for example \((2.823+3.223)^2<36.56\) and \((2\cdot2.811+1.044\cdot.04\cdot36.56)/.478<14.96\). Finally
\[
 d a^2-1+B-\Lambda=E|A-a\Pi|^2
  \le E|F-aI|^2=|C-aI|^2+\mathcal V .
\]
Since \(\Lambda<.04\cdot2.284\varepsilon\), the bound for \(d a^2\) follows. Adding \(a^2\le B\) gives the claim for \(n a^2\). Substituting \(y\ge.9927,\ b\ge.15\) verifies \(1-.15^2(.9927)+16.53(.0073)<1.10\).

**Internal check.** Variations independently rederived both centering identities, the normal Jensen estimate, the noncommuting cubic trace expansion and the scalar endpoints.