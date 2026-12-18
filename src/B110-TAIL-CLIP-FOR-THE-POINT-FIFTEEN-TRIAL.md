# B110. Tail clipping for the .15 high trial, with the original vector field

Use V119, T151 and R200 (the specified high \(h_H\) with cap at 2.5, and low \(h_L(1)=.89\)). For the same regression \(R_h\) and same clip at \(L=2.875\) in V94, \(b^2\|R_h\|_F^2<.071<.077\). Thus R200's pointwise cost .077 times \(s(s-L)_+\) covers this tail error. This does not pay the angular Jensen debit or the paired-kernel comparison.

For all s, \(s|h-.89|\le .8|s-1|\sqrt{(1+s)/2}+.081s(1-r)\). For the low field on the left use \(h_L-.89=(1-s)(.39+.235s)\), and on the right use \(s(1-s^{-3/4})/(s-1)=1-1/(1+s^{1/4}+s^{1/2}+s^{3/4})\) through 1.5 and \(\le1\) thereafter. For the high field, its value at one differs from .89 by .080125 and its Lipschitz constant is .335; multiply by s through 2.5. Above 2.5 it is constant with difference below .291, already dominated by the stated bound at 2.5 and thereafter by monotonicity of \((1-1/s)\sqrt{(1+s)/2}\).

The cubic blend has \(r\ge\beta^2\) for \(\beta=\operatorname{clip}((z-.15)/.78)\), and completing the square in \(\beta\) gives \(1-r\le1.685(1-z)_+\). Since \(s(1-z)=s-p+B\), V119 and ordinary dilation stability give
\[
 \|s(1-z)_+\|_2
 \le \sqrt{.0135/2}+\sqrt{.451\cdot.0225/2}+.0225<.176 .
\]
Therefore \(\|s(1-r)\|_2<.297\). The V94 trace norm inequality, \(Z\preceq.55M,\ M\succeq.4902 bI,\ \zeta\le1.167b\) now give
\[
 b^2\|R_h\|_F^2 \le
 \frac{.15}{.4902(.9175)^2}
 \Bigl[.89\sqrt{.17505}+\sqrt{.55}\bigl(.8\sqrt{.0135/2}+.081\cdot .297\bigr)\Bigr]^2
 <.071 .
\]
No commutativity of the ambient matrices is used.
