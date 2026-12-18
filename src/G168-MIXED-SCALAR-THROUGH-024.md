# G168. Closing down to real angular .20

Under G167's pressure assumptions, the **same pointwise sign** (167.1) holds on \(.20<x\le.24,\ 0<s\le1.70\) using V123's conditional upper bounds on the mean. Specifically set the coefficient m inside its positive part as follows:
\[
\begin{array}{c|cc}
 y=a/b&m&\epsilon\\\hline
[.5,.8]&.51758&.00019\\
[.8,.9]&.51530&.000110\\
[.9,1]&.50801&.0000001
\end{array}
\]
At a common endpoint either row works.

Use exactly G167 with these changes.
* Use R203 rather than R201b; the angular variable is now \((x-.20)/.04\). Use the two relevant rows of (166.1), split at \(x=.22\). For \(s<.88\) use the same angular and hinge reduction with P=.604,.622 respectively.
* In (167.2) the upper bound changes only by adding \(.08(.24-x)\), as follows from the definition. Replace \(-.035\) throughout the lower bound by \(.08(b-x)-1.14b^2\) by V120 and \(u>b\).
* In the positive square subtract \(\epsilon\) rather than .00019 in each y band: \(2(.97575m-.4955)_+^2\le\epsilon\).
* In place of the final \(-.000056\) in the f majorant (that expression is a **lower bound** on the cost-adjusted value), retain \(+.22 B^2(.977-f)-.000001\). Indeed \( .22B^2\le2B(.49-f_*)\le.2213B^2\), and \(.0013B^2(f-.977)_+<.000001\) on this domain. 

Using the G167 polynomial comparison and transforms with y restricted to each displayed interval, the lower bounds on the cleared Bernstein coefficients are:
~~~
           upper X      [0,.7]      [.7,1]       [1,1.025]     [1.025,1.70]
y≤.8         .22       .01022       .00001953      .00005078      .00001148
             .24       .01092       .00007362      .00030190      .00008037
.8–.9        .22       .00998       .00000125      .00000306      .00000306
             .24       .01076       .00023951      .00014134      .00006672
.9–1         .22       .00973       .00013900      .00000237      .00000237
             .24       .01051       .00061277      .00021947      .00016095
~~~
These are direct binomial coefficient tests, with G168-replay for reproduction. No assertion is made here about the separate displacement near the active angular pair.