# G084. Exact prospective rank-four-cylinder arc and finite contact aperture

The only possible strict departures on the rank-four arc after S094 are nonround effective ranks 5–22, strictly between the two comparison knots. The S094 left neighborhood excludes the upper endpoint for a last deficit. Even with just equality at the upper endpoint one can bound the pressure of a *limit of strict-deficit winners* via concavity: at each mass m_i approaching that endpoint, its own pressure is at most [I∞(m_i)−I∞(c)]/(c−m_i), strictly below [j4(m_i)−j4(c)]/(c−m_i), whose limit is b4(c). This does not put that bound on arbitrary equality cases at c, where the round rank-three cylinder genuinely ties. The original aperture argument follows.

## G81. The next transfer and its true finite aperture

The needed equality and an exact open rank-four neighborhood are established in [S094](S094-ENTIRE-BALL-CYLINDER-ARC-AND-RANK-FOUR-ONSET.md). This is only a contact aperture for the remaining rank-four arc. Write \(a=\tau_{45},\ c=\tau_{34}\), with \(j_i,b_i,H_i,A_i,C_i\) as in G74. The same proof works one step lower, and more generally with any branch satisfying the two ordered adjacent crossings, the compact-attainment hypotheses and \(k-1<r_k(m)^2<k+1\) on its own closed arc.

If \(I_\infty< j_4\) somewhere on \([a,c]\), its last deficit contact \(m\) lies in \((a,c]\) and is attained by a nonround smooth compact convex core, stable also after adjoining free Gaussian directions, in a rank \(n\) satisfying
\[
 5\le n\le22,\qquad P=j_4(m),\qquad
 A_n^{-1}(H_4(m))< b \le\min\{b_4(m),\,2/\sqrt{n+1}\}.
 \tag{81.1}
\]
Indeed use the G74 extraction from left-hand deficit masses, including compact flow control of the multiplier. The rank-four equality case is the round core by S59; here \(2.0122<r_4(m)<2.0442\), so its squared radius lies strictly between 3 and 5 and S49/S51 rules out a limit of lower deficits in fixed padded rank. All higher round cores are strictly above the rank-four branch at these masses by the ordered crossings. Lower ranks fail the increasing hazard. The edge cap \(A_{23}(2/\sqrt{24})<1.343612\) excludes every rank \(\ge23\) by S53. At the lower knot itself a separate classification must allow the rank-five sphere \(r_5(a)\in(2.26644,2.26646)\), safely in its stability window; this is not an obstruction to the last-deficit argument.

Numerically useful strict rational lower pressure bounds (in order starting at rank five) are:
\[
\begin{array}{c|rrrrrr}
 n &5&6&7&8&9&10\\\hline
 [a,c]&.50157&.48716&.47601&.46703&.45960&.45331\\
 c&.55675&.54222&.53095&.52186&.51432&.50794\\[2pt]
 n&11&12&13&14&15&16\\\hline
 [a,c]&.44788&.44315&.43896&.43522&.43185&.42880\\
 c&.50243&.49761&.49335&.48954&.48611&.48301\\[2pt]
 n&17&18&19&20&21&22\\\hline
 [a,c]&.42602&.42347&.42112&.41894&.41692&.41503\\
 \text{excluded from mass}&.61489&.61175&.60884&.60613&.60359&.60122
\end{array}
\]
Here \(P/m<.895753,\ b_4(a)\in(.52131638,.52131642),\ b_4(c)\in(.5765981,.5765983)\). The entries in the last row are upper mass cutoffs from the edge cap, **not** pressure floors: from the indicated mass up to c the corresponding rank cannot occur in (81.1). At c these conditions on higher-rank departures from below are different from an unrestricted tie-slope classification.

For detail on the scalar margins, \(j_4-j_5\) is \(>1.30\cdot10^{-10}\) at .60058488 and \(<-6.6\cdot10^{-11}\) at .60058489. This brackets a. Then \(P(a)\in(.53797552,.53797554)\), \(H_4(a)>1.34690828\). G74 gives the bracket on c, sharpened if needed by \(j_3-j_4\) having opposite signs at .61763484 and .61763485; \(H_4(c)>1.3824904\). Evaluating \(A_n\) at the listed floors gives simultaneously \(<1.34690817\) on \([a,c]\) and \(<1.38249004\) at c. For \(n=17,\ldots,22\), upper bounds for the \(C_n\) and lower bounds for \(H_4\) at the cutoff masses are respectively
\[
 (1.376699,1.370116,1.364031,1.358385,1.353127,1.348215),
 \quad(1.376714,1.370130,1.364049,1.358405,1.353130,1.348221).
\]
These inequalities follow by the G74 elementary recurrence for \(F_n,\rho_n\), expanding \(e^{-r^2/2}\) through index 100 and integrating termwise in rank one. On \(0\le r\le5\) the alternating next term bounds the remainder; bracket \(\sqrt{2/\pi}\) to \(10^{-20}\) and the scalar quantiles and square roots between consecutive multiples of \(10^{-14}\). The slightly extended trial domain in rounding the first pressure column uses \(r<5\) for each listed scalar. These are only parameter reductions. In particular none of ranks 5–22 is fully ruled out by this statement.

**G81 endpoint clarification.** If the premise is strengthened to equality on a relative left neighborhood of \(c=\tau_{34}\), then \(m<c\). With only \(I_\infty(c)=j_4(c)\) assumed, \(m=c\) is allowed, but the stated pressure bound applies to the **selected limiting winner from left-hand deficits**, not every winner at c. In fact the deficit winners have
\[
 b_j\le\frac{I_\infty(m_j)-I_\infty(c)}{c-m_j}
 <\frac{j_4(m_j)-j_4(c)}{c-m_j}<b_4(c)
\]
by their own compact-flow upper supports and concavity. Pass to the limit in these multipliers using the G74 flow argument. The legitimate rank-three sphere winner at c has \(b_3(c)>b_4(c)\); it cannot be this limit. Varying an arbitrary winner at c to its right would give only \(b\le b_3(c)\), a different assertion; the present transfer does not claim the stronger bound for such winners. Thus either the neighborhood or the one-sided selection resolves the potential upper-knot ambiguity.

## Independent scalar and pressure audit

The coordinator independently enclosed both adjacent crossings and all pressure-floor and edge-cutoff comparisons using outward rational interval arithmetic, chi recurrences and Taylor remainder, with quantiles isolated to 10⁻¹⁴. Safe intervals for the signs of j4−j5 at .60058488 and .60058489 are (1.29e-10,1.33e-10) and (−6.80e-11,−6.51e-11), respectively. In particular the direction is rank five for m just below this prospective knot. At the larger knot the left and right signs of j3−j4 are positive and negative; the gap between the 23rd edge cap and the minimum rank-four hazard is strict.

Detailed decimal displays of the independent outward calculation:

```json
{
  "k1": [
    1.295085385410772e-10,
    1.3222163413863853e-10
  ],
  "k2": [
    -6.791272329162686e-11,
    -6.519962747573378e-11
  ],
  "k3": [
    1.983164026550714e-10,
    1.9923296959233222e-10
  ],
  "k4": [
    -9.849002443666682e-11,
    -9.757345743337293e-11
  ],
  "h4a": [
    1.3469082867079798,
    1.3469082867100473
  ],
  "h4c": [
    1.3824904172092005,
    1.3824904172116637
  ],
  "edge23": [
    1.343611210327475,
    1.343611210327475
  ],
  "b4a": [
    0.5213163840190512,
    0.5213163840190687
  ],
  "b4c": [
    0.5765981651058738,
    0.576598165105891
  ],
  "pa": [
    0.5379755349645641,
    0.5379755349651928
  ],
  "f": [
    [
      1.3469055582925171,
      1.3469055582925171
    ],
    [
      1.3469073854345017,
      1.3469073854345017
    ],
    [
      1.3469070131651957,
      1.3469070131651957
    ],
    [
      1.3469026217560665,
      1.3469026217560665
    ],
    [
      1.3469046048681947,
      1.3469046048681947
    ],
    [
      1.3469073145267467,
      1.3469073145267467
    ],
    [
      1.3469027632518733,
      1.3469027632518733
    ],
    [
      1.3469081611514355,
      1.3469081611514355
    ],
    [
      1.3469070831970062,
      1.3469070831970062
    ],
    [
      1.346906040816485,
      1.346906040816485
    ],
    [
      1.3469025119875757,
      1.3469025119875757
    ],
    [
      1.346902442356248,
      1.346902442356248
    ],
    [
      1.3469037077044952,
      1.3469037077044952
    ],
    [
      1.3469046776708973,
      1.3469046776708973
    ],
    [
      1.3469056772979007,
      1.3469056772979007
    ],
    [
      1.3469034963498068,
      1.3469034963498068
    ],
    [
      1.3469052540861142,
      1.3469052540861142
    ],
    [
      1.3469027760764944,
      1.3469027760764944
    ]
  ],
  "t": [
    [
      1.3824861929215766,
      1.3824861929215766
    ],
    [
      1.3824889883569456,
      1.3824889883569456
    ],
    [
      1.3824888454349944,
      1.3824888454349944
    ],
    [
      1.382486197969193,
      1.382486197969193
    ],
    [
      1.3824840916605088,
      1.3824840916605088
    ],
    [
      1.3824900233803223,
      1.3824900233803223
    ],
    [
      1.3824898617773782,
      1.3824898617773782
    ],
    [
      1.3824884597678377,
      1.3824884597678377
    ],
    [
      1.3824894307585185,
      1.3824894307585185
    ],
    [
      1.3824867139190031,
      1.3824867139190031
    ],
    [
      1.382484772210512,
      1.382484772210512
    ],
    [
      1.3824900089892567,
      1.3824900089892567
    ]
  ],
  "cut": [
    [
      17,
      ".61489",
      [
        1.3766981994919978,
        1.3766981994919978
      ],
      [
        1.3767147056426778,
        1.3767147056450717
      ]
    ],
    [
      18,
      ".61175",
      [
        1.3701151890816554,
        1.3701151890816554
      ],
      [
        1.3701303737715504,
        1.3701303737738677
      ]
    ],
    [
      19,
      ".60884",
      [
        1.364030588242801,
        1.364030588242801
      ],
      [
        1.36404970151579,
        1.364049701518039
      ]
    ],
    [
      20,
      ".60613",
      [
        1.358384469957611,
        1.358384469957611
      ],
      [
        1.3584050661851357,
        1.3584050661873233
      ]
    ],
    [
      21,
      ".60359",
      [
        1.3531265370141914,
        1.3531265370141914
      ],
      [
        1.35313009730127,
        1.3531300973034017
      ]
    ],
    [
      22,
      ".60122",
      [
        1.3482142191117228,
        1.3482142191117228
      ],
      [
        1.3482215351809401,
        1.3482215351830211
      ]
    ]
  ]
}
```
