# R155. Continuous dispersion forces discrete rank, by a cubic rounding map

This lemma uses no smoothness or variational hypothesis. Take finitely many \(\alpha_i\ge0\) with \(\sum\alpha_i^2=1\). Write \(x=\sum\alpha_i^3,\ V=\sum\alpha_i^2(\alpha_i-x)^2,\ v_j=j^{-1/2},\ x^{-2}=j+p,\ j\ge1\) integral and \(0\le p<1\). Thus x and V are the mean and variance of \(\alpha\) with weights \(\alpha_i^2\).

**A direct bound, no optimization.** Let \(H(t)=t^2(3-2t)\) and let \(\tau\in[0,1]\) be its unique inverse value at p in that interval. Then
\[
 V/x^4\ \ge\ \tau^2(1-\tau)^2\ \ge\ p(1-p)/4 .                     \tag{155.1}
\]
To prove it put \(t_i=\alpha_i/x\); then \(\sum H(t_i)=j+p\). On \([0,1]\), \(f(H(t))=t^2(1-t)^2\) defines a concave function, since \(f'(H(t))=(1-2t)/3\). Its endpoint values vanish. On \(1<t\le3/2\), \(0\le H(t)\le1\) and \(f(H(t))\le(1-H(t))/3=(1-t)^2(1+2t)/3\le t^2(1-t)^2\). If some \(t_i>3/2\), its cost alone exceeds \(9/16\), so the result is immediate. Otherwise sum the concave costs \(f(H(t_i))\): preserving the sum of two fractional arguments and pushing to an endpoint cannot increase the total if the lower-cost endpoint is chosen. Repeat, leaving at most one fractional argument p. This proves the first bound. The second follows from \(H(t)(1-H(t))=t^2(1-t)^2[4-(2t-1)^2]\).

Rationalizing both factors, with \(u=x^{-2}\), gives
\[
 \frac{(v_j-x)(x-v_{j+1})}{x^2 V}
 \le\frac{4u^2}{\sqrt{j(j+1)}(\sqrt u+\sqrt j)(\sqrt u+\sqrt{j+1})}
 \le\frac{2(j+1)}{j+\sqrt{j(j+1)}}\le1+\frac{3}{4j}.
\]
Here the first right hand side increases in u, and the last step is \((r-1)^2(3r+1)\ge0\), \(r=\sqrt{1+1/j}\). Products with \(V=0\) are read after cross multiplication. Also directly, for \(k=\#\{i:t_i\ge1/2\}\),
\[
 |x^{-2}-k|\le8V/x^4 ,
\]
since \(|H(t)-\mathbf1_{t\ge1/2}|\le8t^2(1-t)^2\) by the two factorizations at 0 and 1, for every \(t\ge0\).

**If an exact coefficient is needed.** For \(j\ge4\),
\[
                 (v_j-x)(x-v_{j+1})\le x^2 V .                          \tag{155.2}
\]
This slightly tightens Rank R136's loss bound; when only an asymptotic estimate is needed, (155.1) suffices. As in R136 minimize V at fixed x, retaining the face of the positive coordinates. A non-node has independent quadratic and cubic constraints. The Lagrange equation \(4a^2-3\lambda a-2\mu=0\) leaves two positive values \(A>B\); the smaller one cannot be repeated since the second variation in two opposite B entries is twice \(4B(B-A)<0\). Hence for some \(t\in(0,1)\) the spectrum is \(A,\ldots,A,tA\), with j copies of A since \(x=(j+t^3)/(j+t^2)^{3/2}\) decreases from \(v_j\) to \(v_{j+1}\), and \(V=jt^2(1-t)^2/(j+t^2)^3\).

Instead of rationalizing by a uniform lower bound, use Taylor's formula:
\[
 \frac{(j+t^2)^{3/2}/\sqrt j-j-t^3}{t^2}\le 
      L=\frac32-t+\frac{3t^2}{8j},\quad
 \frac{j+t^3-(j+t^2)^{3/2}/\sqrt{j+1}}{(1-t)^2}\le
      R=\frac12+t-\frac{3(1+t)^2}{8(j+1)}
                -\frac{(1+t)^3(1-t)}{16(j+1)^2}.
\]
These are the upper quadratic bound for \((1+t^2/j)^{3/2}\) and lower cubic bound for \((1-(1-t^2)/(j+1))^{3/2}\), respectively. It suffices that
\[
 D=128j(j+1)^2\{ j(j+t^3)^2-(j+t^2)^3 L R\}\ge0 .
\]
For a short binomial check, put \(j=4+w\) and \(t=(a+by)/(1+y)\), multiply D by \((1+y)^{12}\). The minimum **nonzero** coefficients in \(w,y\) on \([a,b]=[0,1/2],[1/2,3/4],[3/4,1]\) are respectively \(32,8,8\), with \(89,89,91\) nonzero coefficients and no negative ones. To reproduce, replace each \(j^i t^k\) at \(w^l y^h\) by
\[
 \binom il 4^{i-l}\sum_r\binom kr a^{k-r}b^r\binom{12-k}{h-r}
\]
with out-of-range binomials zero. This proves (155.2). Its coefficient 1 is asymptotically necessary: use \(t=1/2\) in the same spectra and let j grow. In that limit both exact Taylor ratios tend to 1.

The argument concerns local curvature spectra only; neither it nor an interpolated scalar kernel rules out a spatially varying spectrum.

**Internal check.** The coordinator checked the concave cubic-cost argument, its endpoint factors, and recomputed the exact three coefficient arrays: positive minima 32, 8, 8 with 89, 89, 91 nonzeros and no negatives.
