# R189. Sharp common radial estimate for .30≤x≤.38

R184 applies unchanged to this x interval with its endpoint rows replaced as follows (Bernstein coordinates at .30 and .38; same denominators and same b-normalization as R184).

```
L .30 D=1000000
A: -1657000 -1657000 -1605686 -1503256 -1353955 -1171553 -962761 -759338 -546506 -347585 -154503 27704
B: 0 0 228 1420 3189 7780 9919 12020 13613 13679 13381 12636
L .38 D=1000000
A: -1657000 -1657000 -1605654 -1503467 -1352307 -1170044 -951463 -746645 -532633 -329530 -136676 45725
B: 0 0 217 1973 2400 13541 6677 19965 14559 16404 15900 14920
R .30 D=8000000
A: 221632 4230186 8743121 13458632 17980308 22058178 26055709 29017716 31949840
B: 101088 84698 36687 -39705 -89077 98016 -365036 120600 29800
R .38 D=8000000
A: 365800 4378622 8854617 13489075 17973957 22086631 25949904 29022312 31945752
B: 119360 97800 39010 -49119 -135788 -40878 -266809 82286 36088
```

Exact value/slope matching follows by the R184 relation \(R_0=8L_{11}, R_1-R_0=22(L_{11}-L_{10})\) for each A and B row. At infinity use \(31949840+29800<32000000,\ 31945752+36088<32000000\). With the same ODE and polynomial test in Bernstein degrees \((5,6,22)\), now on halves of x, full b interval, and quarters of the radial variable for both L and R, the minima exceed
\[
 (.000526,.000360,.000432,.000791,\ .000151,.000160,.000531,.000344),
\quad (.00800,.00228,.01455,.00471,\ .00149,.00432,.02617,.00583)
\]
respectively (first four lower x half). The R184 maximum principle thus proves the estimate, not including angular or gradient costs. The JSON coefficients, exact rational replay and output are optional arithmetic aids.
