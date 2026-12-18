# S-OPTION-21a. A single quadratic dual replaces the weak-axis polynomial check

This replaces **only §2** of S-OPTION-21, with precisely the same input and output. In particular neither the field nor the slope 43 is changed. One constant multiplier, rather than the test optimized separately at each eigenvalue, suffices for its scalar lower bound. There is no polynomial chart or subdivision.

Write \(x=g+z,\ g=.495,\ z\ge0,\ q=6.66-8D-27D^2,\ s=5.2\) and \(f(x)\) for S-OPTION-21's
\[
 1.02268\{2.62y-.58D-4x^2-.62x-.0324[(2.116+7.86y)x^2-6x^3]\}.
\]
Thus \(f\le f(g)|_{y=1,D=0}<1.31\), and expanding at g gives
\[
 f(g+z)\ge f(g)-4.87z-4.13z^2 .
\]
Indeed the two downward coefficients are largest at \(y=1\), below \(4.865,4.127\), and the cubic term is positive.

If \(43z\ge q\), S21 (3) is automatic. Otherwise \(z<q/43<.155-.18D\). The fixed dual test gives
\[
 \begin{aligned}
 f_+^2&\ge(y-x)^2[2sf-s^2(y-x)^2],\\
 2sf-s^2(y-x)^2
 &\ge 2sf(g)-s^2(y-g)^2\\
 &\qquad-z\{9.74s-2s^2(y-g)+(8.26s+s^2)(.155-.18D)\}.
 \end{aligned}
\]
The brace is at most \(42.84801\), by \(y\ge\max(.8,.971-D)\): its two affine upper bounds meet and the smaller is maximal at \(D=.171\).

Finally \(2sf(g)-s^2(y-g)^2-q\) is concave in y. At \(y=1\) it exceeds \(.0301+1.83D+27D^2\); at \(y=.971-D\) it exceeds \(.0105+.3709D-.04D^2\). Both are positive on \(0\le D\le.20\). This proves
\[
             f_+^2\ge [q-43(x-g)](y-x)^2
\]
as required. Since the test is taken against the positive part, no extra sign argument on f or connectedness of a pressure subregion is required.