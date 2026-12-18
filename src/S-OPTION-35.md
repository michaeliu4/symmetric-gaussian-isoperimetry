# S-OPTION-35. One quadratic underneath the last contact comparison

This is an optional substitution only for the final paragraph of G314 §3, after its 8 lower power rows. It does not change their values, the truncation or either aperture. No degree elevation, pressure split, or new analytical input is required.

For each printed \(P(x)=\sum_{i=0}^6 p_i x^i\), use the quadratic \(Q\) interpolating the value and derivative at \(1/2\), and the value at 1. Then
\[
 P-Q=(1-x)(x-1/2)^2 H,\qquad
 H=-p_3-p_4(2+x)-p_5(11/4+2x+x^2)-p_6(13/4+11x/4+2x^2+x^3).
\]
Indeed the two sides agree in degrees 3 and higher and at the interpolation data. In all eight rows
\[
 H(0)\ge223.5,\qquad H'(x)\ge-p_4-4p_5-(39/4)p_6\ge71.5,\qquad 0\le x\le1.
\]
Hence \(P\ge Q\). The three coefficients of \(16 Q\), in increasing order, are
\[
\begin{array}{rrr}
259&-814&2203\\1379&-1986&1999\\3399&-5330&2555\\4511&-6538&2395\\
190&500&462\\3006&-2144&418\\5378&-8060&3258\\8210&-10704&3230
\end{array}
\]
by \(Q=P(1/2)+P'(1/2)(x-1/2)+4[P(1)-P(1/2)-P'(1/2)/2](x-1/2)^2\).
Rows 1 and 2 have negative discriminant; row 5 has only positive coefficients. In the other rows \(Q\) decreases to \(Q(1)=P(1)\ge23\). This establishes the strict sign by the same interpolant in every row.
