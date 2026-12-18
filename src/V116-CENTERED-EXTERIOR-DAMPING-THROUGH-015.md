# V116. Sharper exterior damping by the integral Taylor chord

In the T134 maximizing-hazard setting assume \(0<b\le.15\) and \(0<a=1/U<b\). The V106 bounds extend as follows:
\[
 .679<\omega<.76,\qquad
 \frac{W(1)}b<1-y+\frac b\omega(1-y-L),\quad
 y=\frac ab,\quad L=\frac{\Lambda}{b^2}.
\]
This is an integrated slope constraint, not an exclusion.

Use the notation \(I_j,f(z),l,J,h,u\) of V106. As there, the t-mean ratios \(I_j/I_{j-1}\) decrease with b for fixed a, so use \(b=a\) to bound them from above. The lower bound on \(\omega\) follows from T134 §2 replacing .38 by .15: \(F(.15)\in(.8159441147,.8159441148), F(.45)\in(.6994974511,.6994974512)\) give a comparison mean \(>.67970\).

For the upper bounds use \((j,l)=(3,1),(2,.76)\), and set
\[
 K(z)=\int_0^z t^{j-1}(t-l)^2(1.83-.226t)\,dt.
\]
Up to \(t\le 4\),
\[
 \frac{2+al+at}{(1+at)^2}\ge1.83-.226t.
\]
Indeed after clearing denominators the difference is concave in a; at 0 obvious, at .15 use \(l=.76\), giving
\(.284-.173t+.026625t^2+.005085t^3\), positive by the negative discriminant of its quadratic part. Hence the inner integral for \((1+al)^2(I_j-lI_{j-1})\) is at most \(J-aK\) for \(z\le4\). Beyond 4 use \(z^{j+1}/(j+1)\): \(f(4)\le\exp(-16+.15h(4)/1.15)<e^{-13.73}\), \(-(\log f)'\ge 6\), and \(z^4\le4^4e^{z-4}\) make this tail smaller than .000017.

For \(0\le z\le4\), the single-crossing estimates of V106 give
\[
 -.1\le u\le ah/(1+a),\quad u\ge ah\text{ on }J\le0.
\]
On \(J>0\) take the upper exponential with \(v=ah/(1+a)\). Since \(v\le .2z^2\),
\[
 e^v=1+v+v^2\int_0^1(1-t)e^{vt}\,dt
 \le 1+v+v^2(2+e^{.2z^2})/6
\]
by the chord, retaining the favorable first moment. Thus
\[
 (J-aK)e^u\le J(1+ah)-.90aK
 -a^2J_+h/(1+a)+a^2J_+h^2(2+e^{.2z^2})/6 .
\]
These are the needed one-sided moments, integrated against \(e^{-z^2}dz\) on \([0,4]\):
\[
\begin{array}{c|rrr|rrr}
 j&J<&Jh<&K>&J_+h>&J_+h^2<&J_+h^2e^{.2z^2}<\\\hline
 3&-.000499&.03692&.05308&.02269&.07025&.36330\\
 2&-.00171&.02641&.06479&.01158&.04194&.19362
\end{array}
\]
As in V106 expand each polynomial, starting \(J_+\) at \((j+1)l/j\); for \(e^{-\lambda z^2}\) integrate terms 0 through 89 of the series with the absolute term 90 as error. Dropping the favorable fourth column, the resulting convex quadratic upper bounds including the tail are negative at \(a=0,.15\). Thus \(\omega=I_2/I_1<.76,\ I_3/I_2<1\); apply T134's Jensen and exterior normal comparison to conclude.