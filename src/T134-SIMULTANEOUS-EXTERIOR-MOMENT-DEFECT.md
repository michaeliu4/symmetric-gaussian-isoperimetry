# T134. Quantitative exterior slope defect and a centered matrix price

**Setting.** At a T133 positive maximizing hazard knot, write \(a=1/U,\ x=1/R\), so \(0<b/2\le a<x<.378,\ b<.38\). Let \(A=d\nu\), \(q=\operatorname{tr}A^2,\ H=\operatorname{tr}A=u-b,\ Q=Eq,\ \Lambda=1-Q-ba\ge0\). Matrices \(M=EA,Z=EA^2,B=M-bZ\) are as in T129, with \(M\succ0,B\succ0\). The result supplies a simultaneous angular and support budget rather than a comparison theorem.

For \(t\ge0\) use
\[
 W(t)=E\operatorname{tr}\frac{A(A-a I)^2}{I+tA},\qquad
 L(t)=\int_t^\infty e^{-\Psi(a,b,z)}\,dz,\qquad
 d\mu(t)=\frac{tL(t)}{(1+at)^2}\frac{dt}{N},\qquad \omega=E_\mu t ,
\]
where N normalizes and
\[
 \Psi(a,b,z)=\tfrac12 z^2+bz+(1-ba)\int_0^z\frac{r}{1+ar}\,dr.
\]
Then
\[
 \boxed{\quad
 \Lambda+\omega W(1.2)
 \ \le\ \Lambda+E_\mu[tW(t)]\ <\ (b+\omega)(x-a),
 \qquad .586<\omega<1.2 .\quad}                                        \tag{134.1}
\]
In particular \(W(1.2)<(1+b/.586)(x-a)\), while for \(\Lambda\) alone one has \(\Lambda<(b+1.2)(x-a)\).

## 1. Exact loss before integration

Use \(D(a,b)=L(0)\) as in T133. By expanding the two sides, with \(EH=1/a-b\),
\[
 \frac{1-ba}{1+at}-E\sum_i\frac{\kappa_i^2}{1+t\kappa_i}
    =\frac{\Lambda+tW(t)}{(1+at)^2}.
\]
Multiply by t and integrate from 0 to z. The right side therefore gives the **excess** of the mean log exterior normal Jacobian over the log Jacobian of the model pressure sphere, including the common Gaussian factor. Exponentiate by Jensen and use \(e^y\ge1+y\) before integrating z. The actual exterior integral is \(D(x,b)\); hence
\[
 D(x,b)-D(a,b)\ge N(\Lambda+E_\mu[t W(t)]).
\]
But \(D_x(a,b)=N(b+\omega)\) from differentiating the displayed \(\Psi\), and T131 gives strict concavity. This proves the strict inequality in (134.1).

## 2. Elementary uniform moment constants

By Jensen on the probability \(d\mu_1=t\,d\mu/\omega\), we have \(E_\mu[t W(t)]\ge\omega W(E_{\mu_1}t)\). We show
\(.586<E_\mu t\le E_{\mu_1}t<1.2\).

For the lower bound use stochastic comparison to the density
\[
 t e^{-.76t}\int_t^\infty e^{-z^2-.38z}\,dz .
\]
Indeed \(e^{.76t}/(1+at)^2\) is increasing, and \(z^2+.38z-\Psi(a,b,z)\) is increasing by \(\Psi_z\le2z+b\). Thus both density ratios, including the ratio of tail integrals, are nondecreasing. For the comparison density put \(F(c)=\int_0^\infty e^{-z^2-cz}\,dz,\ G(c)=(1-c F(c))/2,\ H_2(c)=(F(c)-cG(c))/2\). These are its untruncated Gaussian moments of orders 0 through 2 before the t integration. Put
\[
 T=F(.38)-F(1.14)-.76G(1.14).
\]
The comparison mean is \([2T-.76^2 H_2(1.14)]/(.76T)>.586\) by exchanging integrals. For a short arithmetic check,
\(.72416481<F(.38)<.72416483\), \(.51533178<F(1.14)<.51533180\);
use \(F(c)=e^{c^2/4}[\sqrt\pi/2-\int_0^{c/2}e^{-t^2}\,dt]\), the first 12 exponential terms with the next absolute term doubled as error for both series, and \(3.14159265358<\pi<3.14159265360\).

For the upper bound let \((t,z)\) have joint normalized density
\[
 {\bf1}_{0\le t\le z}\frac{t^2}{(1+at)^2}e^{-\Psi(a,b,z)} .
\]
Its t marginal is \(\mu_1\). Denote expectation by \(E_*\) and \(p(t)=at/(1+at)\). The conditional t density is increasing and its ratio to \(t^2\) is decreasing, so \(z/2\le E_*[t\mid z]\le3z/4\) and \(2E_*[p(t)\mid z]\ge p(z)\) by concavity. Simultaneous scaling of both integration variables gives, with \(j=0,2\),
\[
 E_* z^j[z\Psi_z+2p(t)]=(4+j)E_* z^j .
\]
The integrands have Gaussian tails, so differentiation is legitimate. Since
\(z\Psi_z=(2-p(z))z^2+bz/(1+az)\ge z^2\),
we obtain \(E_*z^4\le6E_*z^2\). Jensen with weight \(z^2\) now gives
\(E_*z^2p(z)\le E_*z^2\,p(\sqrt6)\).
Conversely Cauchy gives
\[
 E_*p(z)\ge \frac{a(E_*z)^2}{E_*z+aE_*z^2}
   \ge \frac{p(\sqrt6)}6 E_*z^2 ,
\]
using \(E_*z\ge E_*z^2/\sqrt6\) by interpolation of moments. Thus
\[
 4\ge [2-\tfrac56p(\sqrt6)]E_*z^2,\qquad
 E_{\mu_1}t\le\tfrac34\sqrt{E_*z^2}<1.2 ,
\]
since \(p(\sqrt6)<1/2\). This proves (134.1).

## 3. Noncommuting matrix price on the same defect

Let \(c_i\) be the eigenvalues of \(M^{-1/2} Z M^{-1/2}\), with orthonormal eigenbasis \(e_i\), and \(m_i=e_i^\top M e_i\). Then
\[
 \begin{split}
 W(t)&\ \ge\ \operatorname{tr}[(Z-aM)(M+tZ)^{-1}(Z-aM)]
      =\sum_i m_i\frac{(c_i-a)^2}{1+t c_i},\\
 \Lambda&\ \le\ \frac{b}{1-b^2a^2}
  \operatorname{tr}[(Z-aM)(M-bZ)^{-1}(Z-aM)]
      =\frac b{1-b^2a^2}\sum_i m_i\frac{(c_i-a)^2}{1-b c_i}.
 \end{split}                                                           \tag{134.2}
\]
For the first inequality use Schur on \(A^{1/2}(A-aI)(I+tA)^{-1/2}\) and \(A^{1/2}(I+tA)^{1/2}\). For the second start with \(1-Q\le b\operatorname{tr}Z B^{-1}Z\) from T125, express \(Z=[a B+(Z-aM)]/(1-ba)\), and use \(\operatorname{tr}(Z-aM)=-\Lambda,\ \operatorname{tr}B=(1-ba)^2/a+b\Lambda\). The equalities follow by conjugation, not by commuting M and Z.

Consequently if \(c_i\le c_0<1/b\) for every i, then
\[
 \Lambda\ \le\ \frac{b(b+\omega)}{b+\omega(1-b^2a^2)(1-b c_0)/(1+1.2c_0)}(x-a).
\]
This inequality and (134.1) retain the small factor \(x-a\); a bound on \(c_i\) is a **mean** curvature restriction, not a principal-curvature cap. No equality or contradiction at nonzero \(x-a\) follows yet.

**Sharper identity.** The valid second estimate in (134.2) strengthens to \(\Lambda\le b\,\mathrm{tr}[(Z-aM)B^{-1}(Z-aM)]\). In the substitution proof the coefficient multiplying \(\Lambda\) is \((1-ba)^2-b^2a^2+2ab=1\) exactly. T135 retains the weaker correct bound, so its margins are unchanged. Rank independently checked the moment comparison and this cancellation.
