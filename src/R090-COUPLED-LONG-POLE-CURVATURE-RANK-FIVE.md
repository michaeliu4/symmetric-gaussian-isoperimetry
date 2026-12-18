# R090. Coupled long-pole curvature constraint in low-pressure rank five

Rank's R91 and R91a build on [G079](G079-LOEWNER-SHAPE-NORMAL-COVARIANCE-SANDWICH.md), [R087](R087-BALL-ARC-LOW-PRESSURE-POLES-RANKS-FIVE-TO-NINE.md) and [R075](R075-RANK-FOUR-SUPPORT-AT-DISK-CONTACT.md) for the exact scaled R70 polar polynomial conventions. The coordinator checked the AM–GM identity and reproduced all 24 R91a polar coefficient tests in exact rational arithmetic at the six pressure endpoints. The results are listed after the note. The long-axis hypothesis is essential; these are not standalone rank-five cost exclusions.

## R91 (Rank). Retaining the curvature budget at a long pole

This is a coupled support test for use with Variations' shifted angular comparisons; **not** a standalone circumradius bound. Use the smooth compact convex even-volume-stable stationary core notation of R70–71 in rank five. Let \(q=|A|^2,\ H=u-\mu\). On either of the two strips below, **if** the circumradius is at least \(L_0\), then
\[
 E\left[\gamma(q-.5)+.15\left(.08-(u-2.05)_+^2\right)\right]<0.
 \tag{91.1}
\]
Here the positive part may also be dropped.

    μ strip          L₀      γ        η
    [.5567,.605]     7.8    .1065    .138
    [.605,.620]      7.6    .112     .142

Proof. Write \(e\) for the axis of a longest pole, \(m=E\nu_e^2,\ z=|\nu_e|,\ s=|x_e|,\ B=3-Eq\). By the R85 first row's pressure quartic (valid for every \(\mu\ge.5567\)) one has \(m>.047\). Moreover \(m\le Eu^2/L_0^2\le6/L_0^2\), because \(u\ge L_0 z,\ E|x|^2=4+\mu U,\ \mu U\le2\). The centered coordinate stability test at that axis gives
\[
 E s z\ge E x_e\nu_e\ge\frac{\mu}{B}(1+2m).
\]
For clarity, if the centered vector bound is first applied only to T-eigenvectors, its full directional version follows as in R49 or by the following argument (parent observation). With \(S=T=E x\nu^\top,\ M=E\nu\nu^\top\), stability centered on \(x_v\nu\) yields
\(B S^2\succeq\mu(S+SM+MS)\).
Conjugating by \(S^{-1}\) gives \(S^{-1}+MS^{-1}+S^{-1}M\preceq (B/\mu)I\). Invert this Lyapunov operator by integrating conjugation by \(\exp[-(I/2+M)t]\) for \(t\ge0\); inversion is order-preserving. Thus \(S\succeq(\mu/B)(I+2M)\), proving the directional statement.

For \(B_0=2.5\), AM–GM implies
\[
 \frac{\mu(1+2m)}{B}
 \ge \frac{\mu(1+2m)}{B_0}+\gamma(Eq-.5)
   -\left(\sqrt{\gamma B_0}-\sqrt{\mu(1+2m)/B_0}\right)^2.
\]
The last loss is at most .000504 and .000330 on the two strips respectively, by taking the indicated endpoints for \(m,\mu\) and squaring. This is the advantage of not replacing the pressure trace by a global coarse upper bound.

Use the R70 convention with \(r_0=\mu/B_0,\ c=2.05,\ v=.085,\ \lambda=.15,\ Q(y)=.09293+.10488/(1+.8y)\). Take \(l=L_0-\eta,\ k=c-\eta\), with \(\eta<1/(L_0-\mu_-)\) and \(k/l>1/(1+(L_0-\mu_-)^2)\), hence \((u-c)_+^2\ge(lz-k)_+^2\) as in R71. Split at .35 and 1.6. The R70 ordered polynomial coefficient minima simultaneously at both pressure endpoints exceed respectively

    .00357, .58013, .01448, .96964
    .08574, .44425, 1.25561, .90120.

Thus, exactly as in R69 and R70, averaging the positive expression after division by \((1+.8s^2)^2\) and using the coordinate drift gives
\[
 0<r_0(1+2m)-E x_e\nu_e +\lambda\{E(u-c)_+^2-v\}.
\]
The signed coordinate term is used here since replacing the negative absolute cross term by its signed counterpart before integration can only increase the expression. The upper bound from the centered test applies. The loss is below \(\lambda(.085-.08)=.00075\), proving (91.1).

### R91a. Stronger coupled budget at three levels

In (91.1) one may use **.157 in place of .08** on the following strips (in particular .14 may be used). The columns are the bounds \(L_0,\gamma\) and the constants for \(Q(y)=a_1+a_2/(1+.8y)\).

    μ strip          L₀     γ       a₁       a₂
    [.5567,.580]     8.3    .105    .08536   .09882
    [.580,.605]      7.9    .109    .09139   .10374
    [.605,.620]      7.6    .113    .09608   .10845

Use \(c=2.05,\lambda=.15,\eta=.12,v=.16\), splitting at .32 and 1.6. The same AM–GM correction with \(.047<m\le 6/L_0^2\) loses at most .000353, .000333 and .000289 respectively, each below \(.15(.16-.157)=.00045\). The same four ordered coefficient minima for R70 simultaneously at the two endpoints of each strip exceed

    .01043, .54566, .02919, 1.02846
    .01748, .27695, .05957,  .98845
    .03204, .08332, .24704,  .95384.

This proves the claimed stronger version by the same argument. The linear correction in \(q\) and the choice of parameters here were developed jointly with Variations.

Independent audit (per strip: two endpoint lists of four minimum coefficients, then maximal AM–GM loss):

```json
[
  {
    "vv2": [
      [
        0.010435595526356527,
        0.6172721598709527,
        0.029198894087669115,
        1.0284632265373748
      ],
      [
        0.04669229321989899,
        0.5456653506270716,
        0.7557263999393403,
        1.0293617604700405
      ]
    ],
    "loss": 0.0003525740655921808
  },
  {
    "vv2": [
      [
        0.0174848887276043,
        0.3536770085383822,
        0.059573917574621826,
        0.988455156433535
      ],
      [
        0.05798593762291941,
        0.2769544233457181,
        0.7757124233888404,
        0.9894768086417808
      ]
    ],
    "loss": 0.00033203096719333235
  },
  {
    "vv2": [
      [
        0.03204458977942779,
        0.12929682082077662,
        0.24704985324222498,
        0.9538475187869451
      ],
      [
        0.0545572764,
        0.08332767000437598,
        0.6495486191217809,
        0.954486418454872
      ]
    ],
    "loss": 0.0002880014626298114
  }
]
```
