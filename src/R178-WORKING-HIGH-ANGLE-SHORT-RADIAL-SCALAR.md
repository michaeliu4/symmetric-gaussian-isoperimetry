<!-- Author exact check. Standalone sector calculus and global V102 combination are being audited independently. -->

# R178. Support-interpolated scalar payment beyond the half-angle, short and middle radii

Under V102's hypotheses, with the sharpened .510 of V103, **the scalar inequality of (102.3) holds whenever**
\[
                .50\le x\le1,\qquad 0<s\le1.70,
\]
**using the outer-row prices** \(W=0,\ N=.10(x-.066)^2\). For literal \(x=.50\) the T141 table uses a higher W; keep the adjacent proof there if that W is required. This is not the gradient sign. Inputs are the direct R177 nodal lower functions \(P_j\), T137, V104 (104.1), and V101's frozen \(D(.10)\in[-.010,.002]\). No numerical quadrature is needed.

## 1. Common reduction

Write \(z=H/(sU),\ u/U=sz+B,\ 0\le B\le .004225,\ q=s^2,\ y=s-1\). For \(x>.50\) the \(z\ge .93\) sector cannot occur by V102 §1. Below .065 replace z by .065 in the ensuing lower bound: the mixing parameter r is unchanged there, the positive-part saving decreases and \(z(.93-z)\) increases. Put
\[
 r=((z-.065)/.865)^2,\quad
 f=r f_L+(1-r)(.27+.67s),\quad h=r h_L+(1-r)(1.28-.25s),
 \qquad p_0=r p_L+(1-r).5239q .
\]
The L entries here are comparison functions and **exclude** the scalar D correction. On \(s\le1\) take
\[
 f_L=.49+.22y,\qquad h_L=.905+.14(1-s)+.235(1-q),
 \qquad p_L=q(.083+.043s+.054975q).
\]
On \(1\le s\le1.70\) put
\[
 f_L=.49+.57y-.0053,\qquad h_L=.905(1+.125y)/(1+.875y),
\]
\[
 p_L=(1-.905^2+A-J)\frac{1+.8y+.04y^2}{1+.6y}
 -A\frac{1-.25y}{1+1.25y}+Jq,
\quad A=1.06(.75\cdot.905)^2/1.7,\quad J=(.57^2+.0065)/1.8 .
\]
These are a lower bound for the actual f trial and upper bounds for h and the uncorrected \(sP\) trial. Indeed \(.35(1.0015^{10}-1)<.0053\); the three rational functions bound \(s^{-3/4},s^{1/5},s^{-3/2}\) from above, above and below, respectively, by logarithmic differentiation from \(y=0\). In \(p_L\) the remaining coefficient \(1-.905^2+A-J\) is positive and the subtracted V101 initial adjustment is discarded. The signs of these substitutions on the right use \(q\ge1\).

Define
\[
 (\varepsilon,R,D_*)=
 \begin{cases}
 (.4895,\ (1+s)(y^2+.00106),\ q[.010(1-q)+.002bxs]),&s\le1,\\
 (.49,\ (1+s)(y+.0325)^2,\ .002(q-1+bxs)),&s\ge1.
 \end{cases}
\]
The corrected cost \(\delta sP\) is at most \((q-1+bxs)p_0+rD_*\). Also \(\mathcal D\le R\) since \(1-bx/2\le S\le1\). Use \(.4895\le f_*\le.49\) and \(2Bf_*(f_{\rm actual}-f_*)\ge-.001\). We have \(z\le.827\) by (104.1) and \(f>.510(sz+.004225)\) on both pieces, just by the two affine formulas. Hence the positive part is unnecessary in the comparison. Finally \(d(sx)\ge .889\) and
\[
           \delta h^2/d(sx)=h^2(q-1+bxs^3/d(sx)).
\]
Here the h comparison has already been justified on the right, and on the left it is exact. The separate clipping price is zero. Drop the favorable a term in the R cost and use \(\nu_*J_{\rm hinge}\le.0871 x\) as in V104. Thus it suffices that
\[
\begin{split}
 L={}&P_\diamond +(q-1)(f^2-\varepsilon^2)-.001
        +2(f-.510(sz+.004225))^2\\
   &-h^2(q-1+bxs^3/.889)-(q-1+bxs)p_0-rD_*\\
   &-bs^3x[2.4(.93-z)z+.0871]-.10(x-.066)^2-.0043R-.02(y_+)^4
       \ \ge0 .                                                     \tag{178.1}
\end{split}
\]
Here \(P_\diamond\) is R177's lower envelope obtained by affine interpolation of the four \(P_j(s)\) in x at \(x_j=1/\sqrt j\).

## 2. No subdivision of the radial or support intervals

The bound (178.1) is concave in x on each interpolation interval. On \([x_{j+1},x_j]\) use the common restriction \(z\le(1.492-x_{j+1})/1.20\). Thus for \(P_\diamond=P_j(s)\) the required z upper bounds, including each node's neighboring intervals, are at most
\[
            Z_4=.827,\quad Z_3=.827,\quad Z_2=.763,\quad Z_1=.655 .
\]
Use the relaxed cost arguments \(X_4=.50,\ X_3=.577351,\ X_2=.707107,\ X_1=1\) instead of the \(x_j\) outside \(P_j\): all the costs are monotone. The result is affine in b, so use \(b=0,.065\).

For the left interval expand (178.1) in Bernstein degrees \((4,20)\) on \((z,s)\in[.065,Z_j]\times[0,1]\). For the right, with n the degree of R177's right polynomial, multiply (178.1) by
\[
       \left(\frac{2+y}{2}\right)^n (1+.875 y)^2(1+.6y)(1+1.25 y)
\]
and expand in the same degrees on \((z,y)\in[.065,Z_j]\times[0,.70]\). For example the first factor converts the i-th right Bernstein basis function to \(\binom ni(y/2)^i\). The following are strict lower bounds for every coefficient:
\[
\begin{array}{c|rr|rr}
 &\text{left }0&\text{left }.065&\text{right }0&\text{right }.065\\\hline
4&.10955&.07561&.11178&.07289\\
3&.10710&.08726&.12993&.08455\\
2&.11540&.11450&.23774&.17303\\
1&.04269&.04246&.49542&.38417
\end{array}
\]
These are small fixed polynomial signs, reproducible by the monomial binomial rule in R176; an optional direct rational transcription is supplied. No case is selected by sampling or by restricting allowed curvature spectra. This proves (178.1) and hence the indicated scalar sector.