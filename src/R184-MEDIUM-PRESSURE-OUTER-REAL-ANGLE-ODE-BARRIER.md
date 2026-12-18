# R184. One real-angle barrier across the outer midrange

Use T133/R179 at \(.065\le b\le.10\) and put \(F=4(1-Y_x)\) for the single power \(\psi(sxt)^{1/x^2}\) as in R176. A common estimate for \(.38\le x\le.50\), all \(s\ge0\), is
\[
                     F(s)\ge P(s,b,x).
\]
The actual angular surcharge from T145a can therefore be added directly; there is **no integer-chord loss** in this statement.

Define P by linear interpolation in x of the rows at .38 and .50. On each side use coefficients \((A_i+10b B_i)/D\) in the ordinary Bernstein basis of degree length minus one, indexed in increasing order, with the following rows. L uses \(z=s\) through one, R uses \(z=(s-1)/(s+1)\) thereafter.

```
L 0.38 D=1000000
A: -1657000 -1657000 -1605762 -1504170 -1349698 -1179346 -938476 -762589 -524790 -332199 -138136 43931
B: 0 0 243 3440 -4982 31152 -16921 39889 6136 17028 16270 15236
L 0.5 D=1000000
A: -1657000 -1657000 -1605716 -1502853 -1352115 -1164414 -928889 -725001 -500575 -298446 -104100 77552
B: 0 0 277 611 8612 5714 23048 15550 21572 20898 19912 18640
R 0.38 D=8000000
A: 351448 4356922 8826665 13467871 17902543 22039731 26151086 29040557 31941336
B: 121888 99140 37260 -67255 -113574 -52916 -453857 -32417 -23618
R 0.5 D=8000000
A: 620416 4616760 8998604 13495064 17653086 22340090 25147193 29289882 32032033
B: 149120 121136 54723 -79618 120700 -499360 579369 -299040 -113378
```

At zero the value is \(-1.657<F(0)\) by R183's endpoint estimate, valid also for real angles; at infinity P is below 4 since \(32032033-.65\cdot113378<32000000\). At one the values and first derivatives agree by a direct last/first coefficient difference (\(dz/ds=1/2\) on the right at one).

The ODE of R176 for real x is unchanged. After multiplying
\[
         4(1-.000852bR_*)-\mathcal L P
\]
by exactly the positive clearing factors of R176 §2, the resulting polynomials have respective degrees at most \((3,3,15)\) in \((b,x,z)\). Expand in Bernstein degrees \((5,6,22)\) on the whole indicated b and x intervals and on consecutive quarters of z for L and halves for R. The minimum coefficients exceed, respectively,
\[
 (.000294,.000443,.000615,.004150),\qquad (.01322,.01888).
\]
These are fixed rational binomial identities, with the conversion rule given in R176 §2. By R179 and the maximum principle, this proves the estimate including the join; the separate coefficient replay is optional. This is not an assertion about the spatially mixed gradient or angular prices.
