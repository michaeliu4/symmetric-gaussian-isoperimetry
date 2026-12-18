# B080. Uniform small-radius signed tube bound

For the T131 tilted kernel with \(0<b\le.065,\ .56\le C\le.57,\ 0\le\gamma\le1.004 b\), put
\[
 Y_a(s)=\int (C+\tfrac12\gamma\operatorname{sgn}t)
            e^{-bt-t^2/2}\psi(ast)^{1/a^2}\,dt,\qquad
 B_s=\int (C+\tfrac12\gamma\operatorname{sgn}t)
            e^{-bt-(1+s^2)t^2/2}\,dt .
\]
Here \(0\le a\le1\), \(0\le s\le.30\), \(\psi(y)=(1+y)_+e^{-y}\), and limits at zero apply. For \(T=1/(as)\),
\[
 Y_a(s)\le B_s+1.85\,a b s^3+1.62\,a^2 s^6+
                  \frac{1.14\,e^{-T^2/2+bT}}{T-b} .                \tag{B080.1}
\]
The tail vanishes at \(as=0\). The correction to the lower bound \(4(1-B_s)\) for \(4(1-Y_a)\) is less than .025 uniformly on this box. This is a one-sided bound, not an assertion that the unknown kernel is within .025 of the computed lower bound.

Indeed for \(0\le t\le T\), on both signs
\(\log\psi(\pm ast)/a^2\le-s^2t^2/2\pm v,\ v=a s^3t^3/3\le s^2 t^2/3\); at the inward cutoff use zero. The excess over the Gaussian factor is at most the linear term \(\pm v\) plus \(v^2e^v/2\). The absolute difference of the two tilted weights, after the \(e^{-t^2/2}\) factor is removed, is bounded by
\[
 |\gamma\cosh(bt)-2C\sinh(bt)|
 \le b e^{bt}\max(1.004,1.14t)
 \le b e^{bt}[1.14t+1.004\,1_{t<.881}].
\]
Their sum is at most \(1.14 e^{bt}\). To integrate the two bounds drop the residual factor \(e^{-s^2t^2/6}\le1\) after using \(e^v\), and use \(e^{bt}\le e^{b^2/.15+.0375t^2}\). The odd coefficient is bounded by
\[
 \tfrac13 e^{.065^2/.15}\left[
 1.14\cdot3\sqrt{\pi/2}\,.925^{-5/2}+1.004\, .881^4/4\right]<1.85
\]
and the quadratic coefficient by
\(1.14 e^{.065^2/.15}\,15\sqrt{\pi/2}\,.925^{-7/2}/18<1.62\).
Past T use \(\psi^{1/a^2}\le1\), weight sum at most \(1.14e^{bt}\), and the elementary normal tail bound. Every correction grows with a, b and s in the stated box, so its maximum follows by substituting \((1,.065,.30)\).

The base is explicit:
\[
 B_s=\sqrt{\frac{2\pi}{1+s^2}} e^{b^2/[2(1+s^2)]}
       \left[C-\gamma\left(\Phi\!\left(\frac{b}{\sqrt{1+s^2}}\right)-\tfrac12\right)\right].
\]
No rank, clipping threshold or spectrum check is needed on this very small radial box. It is a tool for a future high-angle multiplier, not a high-angle comparison by itself.
