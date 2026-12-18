# R091. Long-pole alternatives in ranks eight and nine

Adapt the analytic signed coordinate method of [R090](R090-COUPLED-LONG-POLE-CURVATURE-RANK-FIVE.md) to essential ranks eight and nine. For a smooth compact centrally symmetric convex stationary ordinarily even-volume-stable core with \(H=u-b\), let \(L_*\) be the actual circumradius. In each table row assume the stated pressure interval and **\(L_*\ge L_0\)**. Then
\[
 E[\gamma(q-0.6)+\lambda(V-(u-c)_+^2)]<0,\qquad q=|A|^2.
\]
The same bound remains true with the ordinary square. These coupled inequalities neither assert an unconditional radius bound nor exclude any mass range by themselves.

| n | b | L₀ | c | γ | λ | V |
|---:|---|---:|---:|---:|---:|---:|
| 8 | [0.521,0.55] | 10.5 | 2.524 | 0.105 | 0.099 | 0.167 |
| 8 | [0.55,0.58] | 9.8 | 2.54 | 0.113 | 0.128 | 0.168 |
| 8 | [0.58,0.611] | 8.9 | 2.531 | 0.1226 | 0.119 | 0.137 |
| 9 | [0.514,0.55] | 11 | 2.652 | 0.1046 | 0.101 | 0.167 |
| 9 | [0.55,0.58] | 10 | 2.693 | 0.1142 | 0.096 | 0.137 |
| 9 | [0.58,0.633] | 9.5 | 2.664 | 0.1254 | 0.101 | 0.136 |

Use the R090 proof with \(B_0=2.4\), and the following parameters for its polar hinge; \(Q(y)=a_1+a_2/(1+a_3 y)\) and \(v\) is its trial moment budget before AM–GM correction. Here \(y_0\) is the lower bound on the axial normal moment already proved in [R087](R087-BALL-ARC-LOW-PRESSURE-POLES-RANKS-FIVE-TO-NINE.md). It applies throughout each indicated row, including interval endpoints. The upper normal moment bound is \(m_e\le(n+1)/L_0^2\) by \(u\ge L_0|\nu_e|\), \(E r^2=n-1+bU\), and the rank pressure cap \(bU\le2\). The l,k and rolling hypotheses of R090 are satisfied with \(l=L_0-\eta,\ k=c-\eta\). The first hinge split is x and the second 1.6.

| row | v | η | a₁ | a₂ | a₃ | x | y₀ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.17 | 0.062 | 0.092 | 0.085 | 0.75 | 0.311 | 0.048 |
| 2 | 0.17 | 0.067 | 0.088 | 0.107 | 0.827 | 0.341 | 0.058 |
| 3 | 0.14 | 0.045 | 0.105 | 0.116 | 0.894 | 0.377 | 0.072 |
| 4 | 0.17 | 0.082 | 0.092 | 0.1 | 1.213 | 0.303 | 0.05 |
| 5 | 0.14 | 0.08 | 0.095 | 0.106 | 0.78 | 0.346 | 0.064 |
| 6 | 0.14 | 0.083 | 0.11 | 0.103 | 0.895 | 0.37 | 0.08 |

The R70 four polar-polynomial tests are valid by the Bernsteins as in [R075](R075-RANK-FOUR-SUPPORT-AT-DISK-CONTACT.md) and R090. The six pairs of four coefficient minima at the two pressure endpoints, recomputed exactly with rational BigInts, are below (decimals are displays only). The two square-root loss upper bounds are the outward-rounded results at the extreme values of \(b(1+2m_e)/2.4\); the third number is the positive budget \(\lambda(v-V)\).

```json
[
  {
    "row": 1,
    "quarticChecks": [
      [
        0.025331097500747274,
        0.6989037495353436,
        0.06079727111313368,
        0.9697223297761874
      ],
      [
        0.07072521246977001,
        0.5805621040875772,
        1.1384285605464872,
        0.970764714333
      ]
    ],
    "lossAndBudget": [
      0.00020226986965097914,
      0.00020504588019614983,
      0.00029699999999999996
    ]
  },
  {
    "row": 2,
    "quarticChecks": [
      [
        0.0151093215614837,
        0.6699098538053343,
        0.17713939043144217,
        1.572315208055167
      ],
      [
        0.06758008888888889,
        0.5435415507751681,
        1.4073360180378438,
        1.5738389224935365
      ]
    ],
    "lossAndBudget": [
      0.00022654314621605226,
      0.0002225493355978717,
      0.000256
    ]
  },
  {
    "row": 3,
    "quarticChecks": [
      [
        0.011288115555555556,
        0.5327283073081306,
        0.15307519208383744,
        1.9422524773250929
      ],
      [
        0.049427415555555555,
        0.39690350338491515,
        1.1731825846903874,
        1.9447647574115778
      ]
    ],
    "lossAndBudget": [
      0.00027682172515240824,
      0.00027293358151245613,
      0.000357
    ]
  },
  {
    "row": 4,
    "quarticChecks": [
      [
        0.01234726708945514,
        0.7080645506321651,
        0.34882917007336134,
        7.631794002130826
      ],
      [
        0.05201799555555555,
        0.5443758765724593,
        1.6026859529910726,
        7.640652438395797
      ]
    ],
    "lossAndBudget": [
      0.00024553778752513635,
      0.0002472909881867461,
      0.00030300000000000005
    ]
  },
  {
    "row": 5,
    "quarticChecks": [
      [
        0.02026017517014612,
        0.577231078113258,
        0.13112747270379047,
        0.9967792115182543
      ],
      [
        0.07419622290296672,
        0.44467034128274135,
        1.1146823243356387,
        0.9980725370077986
      ]
    ],
    "lossAndBudget": [
      0.00022793604232170686,
      0.00022469941304976678,
      0.00028799999999999995
    ]
  },
  {
    "row": 6,
    "quarticChecks": [
      [
        0.03890390743307035,
        0.5783446270142301,
        0.5221968242381039,
        1.9700500838249175
      ],
      [
        0.10843882,
        0.3380123022026118,
        2.111721316712788,
        1.9745386430075818
      ]
    ],
    "lossAndBudget": [
      0.0003660745478637046,
      0.00036203914209539793,
      0.000404
    ]
  }
]
```
