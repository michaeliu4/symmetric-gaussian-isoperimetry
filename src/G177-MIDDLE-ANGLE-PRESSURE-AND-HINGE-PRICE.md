# G177. Medium-pressure angular certificate with a small-radius rescaling

Use G176's T133 assumptions and T158's spectral hinge. Here \(.15\le b\le.20,\ .22<x\le.38,\ 0<s\le2.5\). Write \(G=s^4V,\ V=\sum_i\alpha_i^4-x^2,\ x=\sum_i\alpha_i^3,\ \sum_i\alpha_i^2=1,\ \nu=\min(s,.95)\), \(J=\sum_i\alpha_i(\alpha_i-x)g(\alpha_i)\) with
\[
 g(t)=.33(.73)^2((t-.24)_+/.49)^3.
\]
Only \(t\le.708<.73\) occurs, since R27 gives \(1/\sqrt d>b/2\ge .075\), so
\[
 x\ge t^3+.075(1-t^2)^{3/2}
\]
for each slot by Cauchy on the other slots. We take \(W=w\mathcal B_\theta\) as in T150, with successive upper x cuts
\[
 (X,w,\theta)=(.24,.60,.65),(.30,.50,.65),(.35,.40,.65),(.38,.36,.70).
\]
These are **pointwise angular** estimates only. Write
\[
 \mathcal A=4s(Y_x-Y_\alpha)-sWG-bs^4\nu J .
\]

## 1. Small radius

For \(s\le .84\) and \(0\le h\le1.28\) we have
\[
 \mathcal A\ \ge\
 \frac{b^2h^2 s^5}{(1-bs x)^2(1-bsP)}V ,
\tag{177.1}
\]
where \(P=.585,.644,.685,.708\) bounds every slot in the corresponding row. This already pays the whole angular pressure loss at the scalar step, by the exact tangent remainder for \(t/(1-bst)\).

Here and in §2 use G166 §1 with its same auxiliary variable \(r=\sum\alpha_i^3(\alpha_i-x)^2/V\) for \(V>0\); when \(V=0\) the claims hold trivially. Both (166.3) and (166.4) hold: the only use of P in those estimates requires a bound on actual slots and \(P>X\); the secant proof is unchanged with this cubic hinge. The logarithmic weights in G166 are valid with \(c_+=.883,\ c_-=-.890\) since \(C\ge1/\sqrt\pi\) and \(|\gamma/b-1|\le.00341\) by R179.

In the G166 tangent proof use \(v=s/\sqrt{1+s^2}\le.645,\ w_1=\sqrt{1-v^2}\), signed normal variable \(y=vY\), and divide by \(v^5 V\) rather than V. The right side to be proved for the resulting angular gain is
\[
 w2^{5/2}
 +\left[b\ell(r)+\frac{1.28^2b^2}{(1-bsX)^2(1-bsP)}\right]w_1^{-5},
 \quad s=v/w_1,\quad \ell\text{ from (166.4)}.
\]
This is separately convex in \(v,b,r\) by positive series. As in (166.5), integrate \(Y^4e^{-A}/Q(D,E)\) against \(1/\sqrt\pi\) on both signs with
\[
 \begin{split}
 A&=(\pm xvY-\log(1\pm xvY))/x^2+(1-v^2)Y^2/2
       \ \pm b w_1Y-\log(1+c_\pm b),\\
 D&=(1\pm .8xvY)^2(1\pm .8rvY)_+,\qquad E=v^4Y^4 V_+/4 .
 \end{split}
\]
Use the \(V_+\) in R204 (\(xr\) before \(P-x_{\rm lo}\), \((P-x)(P-r)\) after), cutting r also at interior tenths. Use successive Y intervals of length .10 up to 5, retaining whole inward intervals with \(.645 X Y\le.96\), and use **three equal** v intervals on \([0,.645]\). Take chords of Q and of the first two summands of A jointly in Y, evaluated at the mean under \(Y^4 dY\). Apply G166's joint tangent to the resulting averages, with references at arithmetic midpoints in \(x,r,b,v\) and Q reference at least .10. It suffices first to check x, r, b endpoints by separate convexity of all the subtracted quantities.

At these endpoints Q is convex in v. For the negative sign use convexity of A in v (the first summand's second derivative is at least \(Y^2\)). On the positive sign separately upper-bound each chord endpoint value of the **sum** of the first two summands by its tangent at the v midpoint k: this is concave in v, since the first summand has second derivative \(Y^2/(1+xvY)^2\). Replace \(w_1\) there by \((1-kv)/\sqrt{1-k^2}\). Thus v endpoints suffice too. With G166 directed estimates, rounding square roots down in units \(10^{-10}\) when used in a denominator or with a negative sign, and \(2^{5/2}<5.656855\), the resulting four minimum margins exceed .5827, .8487, .9487, .9827.

## 2. Above .84

One has
\[
 \mathcal A\ge 10^{-4}c V . \tag{177.2}
\]
Use R204's **real-angle** projection and two-point quadrature in full, with the new P and cubic from above, taking the end of each subrow for its secant price and changing the two log coefficients as in §1. Use \(b\in[.15,.20]\). The two-node Cauchy weights, Q tangent and all other choices are literally those in R204. The sum of \(K Y_2/2\) there exceeds .44. For \(u=1/s\le1\) the magnitude of the possibly adverse second derivative of \(s^5W\) is at most
\[
 2(.60)e^{.65(1-.16)}(.65)(1-1.30(.16))<1.07.
\]
For the curvature sign, use the sharper check below when needed. Here and only here in the reproduction of §2 we verify \(\sum K Y_2/2>.54\) on \(s\ge1\), which exceeds half the displayed bound. For \(u\ge1\) the sign is immediate as in G166.

Columns below give \(1000X,1000P\) and then c on the successive radial sectors cut at
\[
 .84,.88,.95,1,1.03,1.10,1.20,1.30,1.40,1.45,1.50,1.55,1.60,1.65,1.70,1.75,1.80,1.85,1.90,1.95,2,2.05,2.10,2.15,2.20,2.25,2.30,2.35,2.40,2.45,2.50.
\]
Negative entries are intentional.
~~~
230 574 1126 1219 1446 1597 1870 2587 3741 4941 6169 6735 7286 7824 8335 8792 9227 9602 9928 10195 10391 10495 10350 10120 9831 9484 9076 8606 8071 7471 6804 6067
240 585 1142 1235 1458 1605 1876 2587 3729 4915 6120 6675 7217 7747 8221 8666 9066 9405 9690 9900 10014 9861 9646 9374 9041 8648 8191 7670 7082 6426 5699 4900
260 606 1775 1955 2338 2604 2909 3692 4915 6159 7361 7925 8478 8968 9433 9825 10171 10428 10587 10492 10329 10107 9825 9460 9015 8501 7917 7260 6528 5718 4829 3857
280 626 1807 1985 2360 2617 2916 3684 4876 6077 7233 7779 8270 8730 9111 9425 9643 9654 9540 9366 9133 8813 8419 7956 7421 6814 6131 5369 4527 3602 2591 1492
300 644 1839 2015 2380 2628 2918 3669 4827 5972 7088 7582 8035 8412 8707 8845 8805 8687 8509 8270 7944 7546 7078 6537 5922 5228 4455 3599 2657 1626 -333 -2506
320 661 2494 2755 3274 3630 3952 4765 5986 7155 8283 8762 9163 9457 9557 9560 9461 9301 9077 8789 8412 7961 7435 6833 6152 5388 4539 3601 2572 1404 -128 -1807
340 677 2524 2781 3286 3627 3941 4732 5911 7017 8064 8468 8743 8819 8830 8735 8579 8360 8075 7721 7297 6799 6212 5540 4786 3945 3015 1908 487 -1083 -2781 -4611
350 685 2564 2817 3311 3638 3944 4715 5876 6976 7976 8300 8512 8574 8545 8434 8260 8023 7720 7347 6902 6383 5787 5111 4301 3291 2179 832 -678 -2315 -4084 -5989
360 693 2827 3113 3665 4031 4338 5103 6251 7322 8240 8481 8647 8686 8613 8478 8280 8017 7687 7286 6813 6263 5635 4892 3934 2875 1607 159 -1423 -3986 -6738 -9686
370 700 2840 3124 3667 4022 4324 5075 6203 7240 8031 8245 8363 8363 8268 8112 7893 7608 7254 6830 6331 5754 5086 4183 3180 1985 -134 -2426 -4896 -7551 -10400 -13449
380 708 2853 3133 3665 4012 4309 5045 6146 7153 7804 7995 8074 8032 7914 7735 7492 7182 6803 6351 5823 5217 4389 3441 2364 1048 -392 -1960 -3661 -5696 -7900 -10267
~~~

For later use, reducing the final weight from .36 to .30 at the same \(\theta=.70\) (if permitted by the other comparisons) adds .06 \(\exp(.70(1-s^{-2}))\) to \(10^{-4}c\) at \(s\ge1\). No such extra term is required in (177.1).