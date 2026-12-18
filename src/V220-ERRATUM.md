# V220 erratum: displacement conversion at the 15/16 tie

The last displayed identity in the original V220 dropped a term. In R296 notation the correct identity is
\[
a^2(n-r_*)=D+\frac{c-a}{c}(1+a/c-ab).
\]
The difference from the printed right side is \((c-a)(1-(a/c)^2)/c\). The rest of the V220 argument through \(c-a<kD\) was independently cold-checked by Stability. Use \(k=.696\) unconditionally under R296 and \(k=.618\) only with \(L\le1.225T\).

**Corrected uniform transfer.** Put \(F(A)=kd A^2+(1+kb)A-(c+k)\), and \(A_0>0\) its zero. The inequality \(c-a<kD\) forces \(a>A_0\). Let \((q,h)=(.889,.2051)\) for \(k=.696\), and \((q,h)=(.891,.2058)\) for \(k=.618\). In R296's box \(20\le d\le24,\ .2495<c<.2581,\ .2591<b<.262\), one has \(F(h)<0<F(qc)\). For the first bound take \(d=24,b=.262,c=.2495\), yielding respectively \(-.00032897376,-.00018849872\). For the second take \(d=20,b=.2591,c=.2495\), yielding respectively values greater than \(.00113,.00122\); after substituting \(A=qc\) the bounding quadratic is increasing for \(c\ge .2495\). The signs and the derivative at the left endpoint are rational comparisons.

Hence \(h<A_0<qc\), and the coefficient \(E=(1+A_0/c-A_0 b)/c\) is at most \((1+q-h\cdot .2591)/.2495\), less than \(7.359,7.366\) respectively. At \(A_0\), the exact identity and \(c-A_0=kD(A_0)\) give
\[
\frac{S(A_0)}{n-r_*}=\frac{1}{1+kE}.
\]
Since \(S(A)=d+b/A-1/A^2\) is increasing on the relevant interval, \(S(a)>.163(n-r_*)\), or \(>.180(n-r_*)\) with the extra hypothesis; also \(a>.2051\) or \(>.2058\) respectively. These necessary inequalities do not exclude any effective rank. No V221 exclusion had relied on the stronger printed values when the error was found.

Rank R192 contains the same typographical factor, but its upper bound \(2/.242-.25\) still follows from the corrected identity: for \(a<c\) the coefficient is increasing in \(a\), and its value at \(a=c\) is \(2/c-b\).
