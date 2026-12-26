---
title: "Sharp Yang pairing for every even reduction in 64 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior multiplication on $\mathbb C^{64}$ with increasing determinants orthonormal and inner product linear in its second argument. For a unit $2n$-form $Z$ let $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=h$, $|J|=2n-h$. Put $R_h(Z)=Z[h]Z[h]^*$, of trace $\binom{2n}h$.

**Theorem.** For $1\le k<n<32$,
$$
 \max_{\|Z\|=1,\ \deg Z=2n}\lambda_{\max}(R_{2k}(Z))
 =\binom nk\binom{32-n+k}k\bigg/\binom{32}k .
$$
The maximum is over all complex competitors. The 17 new rows cover 46 unordered splits, or 87 choices of $(n,k)$. A split $a/b$ means $2n=a+b$ and $2k=a$ or $b$. The last column counts moves of orders one, two and three in (1).
$$
\begin{array}{c|c|l|r|c}
 z&j&\text{splits}&\text{maximum}&\text{moves}\\\hline
0&(5,12,15)&10/24,\ 10/30,\ 24/30&428298/899&(3,3,4)\\
1&(6,11,15)&12/22,\ 12/30,\ 22/30&1998724/2697&(3,3,3)\\
2&(7,10,15)&14/20,\ 14/30,\ 20/30&2657644/2697&(3,3,4)\\
3&(8,9,15)&16/18,\ 16/30,\ 18/30&15281453/13485&(4,4,4)\\
4&(5,13,14)&10/26,\ 10/28,\ 26/28&444771/899&(4,4,4)\\
5&(6,12,14)&12/24,\ 12/28,\ 24/28&713830/899&(3,4,4)\\
6&(7,11,14)&14/22,\ 14/28,\ 22/28&988380/899&(3,3,4)\\
7&(8,10,14)&16/20,\ 16/28,\ 20/28&5979699/4495&(3,4,4)\\
8&(9,9,14)&18/18,\ 18/28&15281453/10788&(4,4,4)\\
9&(6,13,13)&12/26,\ 26/26&730303/899&(4,4,4)\\
10&(7,12,13)&14/24,\ 14/26,\ 24/26&1043290/899&(4,4,4)\\
11&(8,11,13)&16/22,\ 16/26,\ 22/26&6572727/4495&(3,4,5)\\
12&(9,10,13)&18/20,\ 18/26,\ 20/26&88366663/53940&(4,4,5)\\
13&(8,12,12)&16/24,\ 24/24&1356277/899&(4,4,4)\\
14&(9,11,12)&18/22,\ 18/24,\ 22/24&9493939/5394&(4,5,6)\\
15&(10,10,12)&20/20,\ 20/24&1148766619/620310&(4,6,6)\\
16&(10,11,11)&20/22,\ 22/22&199372719/103385&(6,6,6)
\end{array}
$$
In the table equality holds exactly for the normalized pairing powers
$\omega^n/(n!\sqrt{\binom{32}n})$, $\omega=\sum_{i=1}^{32} e_{2i-1}e_{2i}$, up to phase and orbital unitaries. This is a partial result for [Q]. See [F] for the leading asymptotics.

## Volume and order of proof

Let brackets extract the unit volume coefficient, with signed conjugate complementation determined by $\langle *A,B\rangle=[AB]$. For positive half-degrees $j$ summing to 32 write
$$
 F_j=\max |[X_0X_1X_2]|^2,\qquad
 f(j)=\frac{\prod_i(32-j_i)!}{32!\prod_i j_i!},
$$
with unit inputs of degrees $p_i=2j_i$. Norming both sides of the split, with $*Z$ in the remaining position, gives $F_{(k,n-k,32-n)}$ for the maximum at $2n,2k$. Each maximizing state extends to such a maximizing triple. The paired inputs in one frame attain $f(j)$ by counting. Complementation preserves paired powers up to phase and complementary degree.

Write each triple in nondecreasing order. Sort the resulting 85 distinct triples by the sum of the smallest two entries and then by their minimum $r=j_0$. When the sum is at most 16 use [L]. For minimum at most four use [B6,B8] and the earlier two- and four-particle theorems cited there. These results account for 68 triples. Take the 17 remaining triples in the table order $z=0,\ldots,16$. Write $F=F_j,\ f=f(j)$ for the current row.

Suppose there is a nonpaired maximizing triple, meaning that its inputs are not simultaneously paired in one common frame up to phases. No slot can be paired. Indeed with one paired slot and remaining half-degrees $a,b$ the singular values of the volume pairing divided by $\sqrt f$ on the primitive levels $l$ are
$\sqrt{\binom al\binom bl/(\binom{32-a}l\binom{32-b}l)}$ [I,M]. Only the paired lines at $l=0$ give one. For two equal degrees fix the remaining slot and polarize in the equal ones. The identity $4AB=(A+B)^2-(A-B)^2$ and the parallelogram law show that some normalized diagonal input still attains the maximum. Its fixed slot remains nonpaired. Use this triple in rows 8, 9, 13, 15 and 16. Choose phases to give positive volume. Write
$$
 \rho_i=R_1(X_i),\qquad B_i=R_2(X_i),\qquad B=\tfrac13\sum_i B_i.
$$
Norming and the one-body identity [A] give $X_s X_t=\sqrt F\,*X_i$ at distinct positions $i,s,t$ and $\sum_i \rho_i=I$.

Use the moves $j'=j+q(e_c-e_a)$, $a\ne c,\ q=1,2,3$, for which the sorted destination is earlier in the stated order or identical. Then
$$
 R_{2q}(X_a)\preceq[f(j')/f]R_{2q}(*X_c). \tag{1}
$$
Indeed for a $2q$-form $g$, with $t$ the remaining position,
$F\|\iota_g X_a\|^2=\|g X_c X_t\|^2\le F_{j'}\|g X_c\|^2$,
where $\iota_g$ is adjoint multiplication. Use $F\ge f$ and the earlier value $F_{j'}=f(j')$ or, on permutations, $F_{j'}=F$ with ratio one.

# Mean spectrum

For decreasing eigenvalues $y_i$ of $B$ we use
$$
 y_1<H=\sum_i j_i(33-j_i)/96-b,\qquad
 \sum_i(y_i-x)_+\le H-x .\tag{2}
$$
Here are the substitutions for [T, Mean spectrum]. Read the 17 groups $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$ in **all64.json.gz** in order of $z$. Positions and certificate indices are zero-based. All decimals are exact. The tables are transcribed in **tables64.py**. Divide the integers in $v$ by $10^9$ to obtain $\sigma$ and the three paired amplitude caps $\eta_i$ of [S]. The simultaneous overlap tree $\mathcal T$ [I] bounds the sum of their actual squared amplitudes by $P$ in every common frame. The counts give null leaves and remaining quadratic tests. The six caps in $W_*$ for $R_2(*X_i)$ then $B_i$ pass cases II, II, I, III, III, III of [S] in rows 0 to 3 and II, II, II, III, III, III elsewhere.
$$
\begin{array}{c|c|c|c|rr|rr}
 z&\sigma&\eta&P&\text{null}&\text{tests}&b&x\\\hline
0&.732210184&(.789,.597,.562)&.595&17&178&.447&1.40\\
1&.691530428&(.738,.588,.530)&.515&30&337&.497&1.33\\
2&.659377131&(.690,.595,.508)&.465&83&870&.531&1.28\\
3&.640786975&(.649,.616,.496)&.465&33&347&.535&1.24\\
4&.730005040&(.789,.582,.571)&.590&18&162&.457&1.37\\
5&.686052103&(.738,.568,.539)&.510&26&276&.512&1.28\\
6&.647823720&(.689,.568,.515)&.455&48&418&.547&1.21\\
7&.619623429&(.645,.582,.499)&.420&52&581&.567&1.17\\
8&.608695654&(.608,.608,.494)&.410&65&591&.575&1.16\\
9&.684210528&(.738,.551,.551)&.506&30&280&.516&1.26\\
10&.641793031&(.689,.545,.527)&.445&38&400&.557&1.18\\
11&.605210933&(.643,.552,.510)&.405&45&498&.578&1.13\\
12&.581270852&(.602,.570,.499)&.370&101&1037&.603&1.11\\
13&.600000001&(.642,.527,.527)&.387&80&722&.586&1.11\\
14&.563539494&(.598,.538,.514)&.370&49&500&.597&1.07\\
15&.545454547&(.561,.561,.507)&.365&61&431&.600&1.05\\
16&.523809525&(.555,.526,.526)&.360&52&423&.603&1.03
\end{array}
$$

For any unit eigenmode $g$ of $B$ at $u\ge1/3$,
$$
 R_1(g)\preceq G_\tau(u)I,\qquad
 \tau=1-\frac2{33-r},\qquad
 G_\tau(u)=\frac{1/3+\tau u}{1/2-u+(3/2+3\tau)u^2}.
$$
Indeed for a canonical pair of coefficient $a\ge0$ the occupation inequality of [N,U] uses at most $33-j_i\le33-r$ eligible pairs after the two removals. Summing with $\sum_i\rho_i=I$ and applying Cauchy gives $(3u-1)^2a^2/2+9\tau u^2 a^2\le1-a^2+3\tau u$, as required. The denominator is positive. Differentiation shows that $G_\tau$ decreases above $1/3$ and $uG_\tau$ decreases above $x$.

If $y_1\ge H$, the decreasing canonical pair coefficients of a top mode multiplied by $\sqrt{y_1}$ are individually at most $\sqrt{HG_\tau(H)}$. For $n'=32-d$ the square of the sum of their first $n'$ terms is bounded by the mean removal expectation on the corresponding unnormalized partial pairing sum. Apply the seven prefix comparisons of [Y,W] to $\mathcal B$ at $d=0,\ldots,6$. With $w$ outside particles take active primitive degree $l$ of the same parity from zero through $\min(2j_i-w,2n'-2j_i+w)$. For $a'=j_i-(w+l)/2,\ t=n'-l-a'$ the gain is $a'(t+1)$ and the move coefficients are
$$
 \frac{\mathbf1_{i=a}\binom{a'}q\binom{t+q}q-
 \mathbf1_{i=c}(f(j')/f)\binom tq\binom{a'+q}q}{\binom{n'}q}.
$$
Use four mass and outside prices, six paired charges with $\beta=\binom{n'}{a'}/\binom{32}{j_i}$ at $l=0$, then the allowed moves of orders one and two, in increasing $(q,a,c)$ order. Divide the basic prices by $10^9$.

In the indicated columns replace the basic test by the norming trees of [D,Y]. Keep the full upper cutoff $\min(2j_i-w,2n'-2j_i+w)$ also in the trees. In rows 0 to 3 one input has degree 30, larger than $n'$ at $d=3,4$. The decomposition remains valid. A primitive $l$-form occurs at raising index $a'$ exactly when $0\le a'\le n'-l$, since its divided lift has squared norm multiplier $\binom{n'-l}{a'}$. Thus omitted components are zero. All tested $l=0,1$ positions of the correct parity remain present. For any triple of components in [D, (3)] the total raising index still equals $n'-D$ with $D$ the larger of the two other primitive degrees. The proof there only uses the divided powers on the surviving strings. The derivative tests use $l=0$ components and the same norming estimate on the remaining terms. Use the present $j,f,\eta,P$, three prices per tested component and the 40 additional derivative prices at $d=2,3$ with tangents at $P/3,2P/5,9P/20,P/2$ and derivative ratio $(n'+1-j_t)/(n'+1-j_s)$. The split, coupling and price divisors are $10^4,10^{14},10^{11}$.
$$
\begin{array}{c|rrrr|rr|r}
 z&d=1&2&3&4&\text{leaves}&\text{pivots}&\text{basic checks}\\\hline
0&193.39&189.15&181.44&170.01&57&8802&643\\
1&196.24&192.15&184.25&173.06&49&7458&643\\
2&198.21&194.17&185.99&175.12&51&7932&643\\
3&199.76&195.68&187.25&176.14&35&5731&643\\
4&194.59&190.32&182.27&170.98&48&7040&655\\
5&198.18&194.08&185.90&174.53&52&7540&655\\
6&200.73&196.59&188.40&177.10&51&7731&655\\
7&202.20&198.29&189.64&178.64&43&6753&655\\
8&202.75&198.78&189.91&179.15&47&7781&655\\
9&198.79&194.71&186.49&175.02&64&11038&659\\
10&201.95&197.80&189.34&178.06&43&6713&659\\
11&203.94&199.86&191.53&180.11&51&7505&659\\
12&204.66&200.48&191.52&180.80&120&19776&659\\
13&204.32&200.28&191.95&180.59&44&6702&659\\
14&206.10&202.15&193.03&182.08&32&5224&659\\
15&206.68&202.77&193.38&182.58&41&6677&659\\
16&207.28&203.32&193.80&183.03&53&9243&659
\end{array}
$$
These are caps on squares of prefix sums. Retain basic tests at $d=0,5,6$. In particular the $d=4$ calculation uses the outside squared costs $3/2$ for $(2,2,4)$ and $4/3$ for $(2,3,3)$ and their permutations [D]. First lower each prefix bound to the minimum over itself and all longer prefixes, valid by nonnegativity. The least concave nondecreasing majorant of the resulting bounds has squared increments summing to less than $H-.002$ in every row. Summation by parts against the decreasing coefficients and Cauchy contradict $y_1\ge H$ [D].

If $s\ge2$ modes above $x$ have sum $T\ge H+(s-1)x$, put $J=T+s/3$. The orbital inequality [A,C] requires
$$
 3T^2/32+3J^2/64\le T+s/9+s(T+J)/32+(C_s-s^2/32)/4,
$$
where $C_2=3G_\tau((H+x)/2)+G_\tau(x)$ and $C_s=s^2G_\tau(x)$ otherwise. At $s=2$ the left minus right has positive value and derivative at $H+x$. For $s\ge3$ all six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The replay uses the sharper [C] estimate for each possible count through 2016. This proves (2).

# A common estimate with two variable moments

Use the primitive comparison of [T] and the affine moment bound of [J]. In rows 5 through 16 we subtract an orthogonal scalar component from the crossed product before applying Cauchy. This retains a fourth moment with a favorable sign. In rows 12, 15 and 16 the resulting inequality supplies tighter moment bounds for the next application. Letters a, b and c designate successive stages in the same row. Let $\mathcal C T=\sum_a\iota_{e_a} T L_{e_a}$ with $L_g$ left multiplication, and $\mathcal D$ its Hilbert--Schmidt adjoint.

## Contracted square of the mean

Put
$$
 K>H,\qquad h=.11,\qquad V=\operatorname{Tr}(B-hI)^2,\qquad
 R=\operatorname{Tr}[(B-hI)^2(KI-B)].
$$
Take the constants below in position order, with $b^*=(b_i^*)$ and $m_*=(m_i)$. Assume for now that $\operatorname{Tr}(B_i^2)\le b_i^*$ for all $i$, $V\le V_*$ and $R\le R_*$. Both moments are nonnegative by (2).
$$
\begin{array}{c|r|c|rr|c|rrr}
 z&K&b^*&V_*&R_*&m_*&S&s_V&s_R\\\hline
2&6.58&(37,75,168)&49&40&(143,339,929)&302&4.067&1.554\\
3&6.62&(50,62,175)&52&60&(207,272,948)&372&3.941&2.040\\
5&6.58&(31,106,143)&49&40&(101,546,782)&262&3.902&1.681\\
6&6.65&(37,87,150)&52&50&(143,430,801)&311&4.108&1.900\\
7&6.69&(50,81,156)&56&70&(207,353,817)&415&4.385&2.383\\
8&6.70&(68,68,162)&59&90&(284,284,832)&510&4.365&2.550\\
9&6.59&(31,125,125)&52&50&(101,664,664)&313&4.142&1.892\\
10&6.68&(37,112,131)&56&60&(143,561,679)&375&4.392&2.105\\
11&6.74&(56,100,137)&63&90&(220,461,695)&525&4.588&2.497\\
12a&6.77&(75,93,150)&70&140&(299,378,727)&777&4.358&2.822\\
12b&6.77&(65,78,130)&60&80&(278,346,677)&460&4.409&2.380\\
12c&6.77&(61,72,124)&55&57&(269,332,661)&339&4.013&1.852\\
13&6.75&(56,125,125)&66&110&(220,592,592)&609&4.375&2.541\\
14&6.80&(81,112,131)&73&160&(310,488,606)&872&4.502&2.890\\
15a&6.82&(93,93,137)&77&170&(378,378,620)&948&4.691&2.883\\
15b&6.82&(76,76,102)&53&53&(341,341,535)&299&3.749&1.838\\
16a&6.84&(106,118,118)&84&220&(403,501,501)&1222&5.153&3.011\\
16b&6.84&(80,96,96)&63&96&(350,452,452)&514&4.316&2.317
\end{array}
$$
We claim
$$
 Z=\operatorname{Tr}\left(\mathcal C((B-hI)^2)\right)^2
 \le \Phi=S+s_V(V-V_*)+s_R(R-R_*) .\tag{3}
$$
In a unit eigenbasis of $B$ write $\sigma_i$ for the one-body matrix of the mode at $y_i$, $v_i=(y_i-h)^2$. Then $Z=\sum_{i,j}v_iv_j\operatorname{Tr}(\sigma_i\sigma_j)$. Set $\kappa=10$ in rows 2 and 3 and $\kappa=(2j_2-1)/3$ in every subsequent stage. The scalar parameters are as follows.
$$
\begin{array}{c|rrrrr}
 z&100s&10^5a&10^5b&10^5c&10^5D\\\hline
2&45&4000&430&1020&5400\\
3&45&4000&430&1020&5400\\
5&36&4001&324&1307&4276\\
6&36&3950&297&1282&3976\\
7&36&3915&268&1273&3617\\
8&44&3988&350&958&4771\\
9&36&3983&280&1310&3725\\
10&36&3921&255&1278&3445\\
11&44&3751&311&952&4283\\
12a&56&3788&365&664&5137\\
12b&40&3691&272&1082&3755\\
12c&40&3698&292&1079&4008\\
13&52&3756&340&747&4758\\
14&60&3734&353&598&5035\\
15a&64&3755&359&541&5172\\
15b&36&3536&252&1230&3463\\
16a&76&3847&366&419&5407\\
16b&48&3646&294&821&4163
\end{array}
$$
Put $r_0(u)=1$ up to $s$ and $1-u(u-s)/(u-h)^2$ above it. This is nonnegative and nonincreasing. We have $\mathcal C B=\sum_i(p_i-1)\rho_i/3\preceq \kappa I$ and $\mathcal C I=63I$. Since $r_0(u)(u-h)^2\le h^2+(s-2h)u$,
$$
 C_0=\sum_i r_0(y_i)v_i\sigma_i\preceq LI,\qquad
 L=63h^2+\kappa(s-2h) .
$$
For $0\le u\le v\le K$ the scalar checks verify
$$
 G_\tau(v)(1-r_0(u)r_0(v))+\tfrac D2(r_0(u)+r_0(v))
 \le a+b(2K-u-v)+c(K-u)(K-v). \tag{4}
$$
Here one may use 1 for $G_\tau$ below $s$. Raising arguments below $s$ to $s$ suffices. The direct check uses rational rectangles, bounding $G_\tau$ at the lower endpoint and testing all four corners of the two $r_0$ ranges by bilinearity. The replay clears positive denominators after substituting $v=s+(K-s)t,\ u=s+(v-s)w$ and uses Bernstein subdivision on the unit square. Both checks use the actual $\tau$ for the row.

The fraction $r_0(y_i)r_0(y_j)$ of each summand of $Z$ contributes a total $\operatorname{Tr} C_0^2\le L\operatorname{Tr}C_0$. For the remainder use $\operatorname{Tr}(\sigma_i\sigma_j)\le2G_\tau(\max(y_i,y_j))$ when the larger eigenvalue exceeds $s$. Sum (4) with weights $2v_iv_j$ over ordered pairs, absorbing $DV\operatorname{Tr} C_0$. Since $\operatorname{Tr} C_0\le2V$,
$$
 Z\le 2(aV^2+2bVR+cR^2)+2V\max(0,L-DV).
$$
Subtract the right hand side from $\Phi$, checking both branches of the maximum separately. The gap is concave in $R$, so test $0,R_*$ and minimize each quadratic in $V$ by checking $0,V_*$ and any interior minimum. All gaps are positive. The second check uses tensor Bernstein coefficients on eight equal $V$ intervals times the entire $R$ interval.

## A common primitive test

For each position let $A_i$ be the orthogonal projection of $R_3(X_i)$ onto $\ker\mathcal C$. Divide the four data columns by $10^4$ to get $x_i,y_i',d,q$, respectively.
$$
\begin{array}{c|c|c|rr}
 z&x&y'&d&q\\\hline
2&(2396,2722,2436)&(1847,1104,851)&37091&426\\
3&(2512,2614,2341)&(1425,1226,967)&31590&176\\
5&(2140,2721,2590)&(2618,985,859)&28670&559\\
6&(2222,2588,2433)&(2150,1086,848)&32887&641\\
7&(2319,2484,2330)&(1661,1235,902)&29078&559\\
8&(2383,2383,2243)&(1241,1241,949)&21641&15\\
9&(2117,2656,2656)&(2671,921,921)&31340&606\\
10&(2185,2542,2487)&(2199,967,907)&34743&644\\
11&(2262,2445,2368)&(1692,1129,952)&33224&559\\
12a&(2288,2340,2249)&(1318,1205,1035)&30947&21\\
12b&(2288,2340,2249)&(1318,1205,1035)&28161&21\\
12c&(2288,2340,2249)&(1318,1205,1035)&25627&21\\
13&(2238,2403,2403)&(1732,1042,1042)&34208&585\\
14&(2282,2350,2327)&(1415,1150,1055)&35135&559\\
15a&(2279,2279,2248)&(1198,1198,1130)&27374&45\\
15b&(2279,2279,2248)&(1198,1198,1130)&24910&45\\
16a&(2262,2260,2260)&(1185,1166,1167)&27845&73\\
16b&(2262,2260,2260)&(1185,1166,1167)&25339&73
\end{array}
$$
Write $U_i=\mathcal D B_i,\ U=\mathcal D B$ and define
$$
\begin{gathered}
 \ell_i=60-p_i,\qquad \alpha_i=1-\frac{p_i-2}{60},\qquad
 \nu_i=1-\frac{(p_i-1)(p_i-2)}{60\cdot61},\\
 t_i=\frac1{3\alpha_i},\quad A=\sum_i t_iA_i,\quad
 \theta=\operatorname{Tr} A^2,\quad
 Q=\sum_i(p_i-20)(\rho_i-p_i I/64),\quad\Delta=\operatorname{Tr} Q^2 .
\end{gathered}
$$
Let $W_i$ be multiplication by $X_i$ on three-forms, $D_i=W_i^*W_i$, and $\Gamma_j$ summed one-body action. For the other slots $s,t$ use the error map on two-forms
$$
 J_i=x_iI+y_i'B,\qquad
 E_i g=\frac{*((\iota_g X_s)X_t+(\iota_g X_t)X_s)}{2\sqrt F}-(J_i g)X_i.
$$
The identities of [U, (5)] are
$$
\begin{aligned}
 D_i&=I-\Gamma_3(\rho_i)+U_i-R_3(X_i)
       =\mu_i I-\nu_i\Gamma_3(\rho_i)+\alpha_i U_i-A_i,\\
 W_i^*\mathcal D E_i&=R_3(X_s)+R_3(X_t)+D_i[(1/2-3x_i)I-y_i' U].
\end{aligned}\tag{5}
$$
Here the dimensions in [U] are replaced throughout by 64. The first uses $\mathcal C R_3(X_i)=(p_i-2)B_i$, $\mathcal C U_i=60 B_i+(p_i-1)\Gamma_2(\rho_i)$ and $\mathcal C\Gamma_3(\rho_i)=61\Gamma_2(\rho_i)+p_i I$. The scalar $\mu_i$ drops out on testing with $A$. The second follows from the cyclic removal identity [Y, proof of (7)], which uses even parity and norming, and $\mathcal D J_i=3x_iI+y_i'U$.

## Contraction costs

For a unit odd $n'$-form $T$ use [Y,W] to bound $\operatorname{Tr}R_3(T)^2$. The self traces are simultaneous averages over odd $j=1,3,\ldots,n'$ of
$$
 P_l(j)=\sum_a(-1)^a\binom{n'-j}a^2\binom j{l-a}.
$$
Parity follows from $P_{n'}(j)=(-1)^{n'-j}$ and the top self trace one. Maximize $P_3+\lambda(P_1-(n')^2/64)$ over those $j$, using $\operatorname{Tr}R_1(T)^2\ge(n')^2/64$. The checks use transfer inversion and the explicit formula, respectively.
$$
\begin{array}{c|rrrrr}
 n'&13&15&17&19&21\\\hline
 \lambda&4&49/6&85/6&97/6&85/6\\
 \text{bound}&5239/16&70245/128&329035/384&151677/128&195825/128\\\hline
 n'&23&25&27&29&31\\\hline
 \lambda&24&33&38&39&239/6\\
 \text{bound}&16997/8&179375/64&112581/32&273441/64&656859/128
\end{array}
$$
At $n'=p_i+1$ the bound times $b_i^*$ is strictly below $m_i^2$. Thus by split transposition and Cauchy, $\operatorname{Tr}(R_{p_i-2}(X_i)R_{p_i-2}(T))\le m_i$. Applying the adjoint to $T$ gives the same upper bound on the squared norm of the map $(z_I)\mapsto\sum_{|I|=2} z_I(\iota_{e_I}X_i)$ on families of three-forms [U]. Since $\mathcal C A=0$,
$$
 \tfrac12\mathcal C^2(W_i A)e_a=\sum_{|I|=2}A(e_I e_a)(\iota_{e_I}X_i).
$$
The sum of squared norms over $a$ is at most $3m_i\theta$. For $j=0,1,2,3$ the contraction factors on strings starting at input degree $j$ satisfy
$$
 (3-j)(62-p_i-j)\le\ell_i+\frac2{\ell_i+1}\binom{3-j}2\binom{63-p_i-j}2 .
$$
As in [U, (6)] this gives
$$
 \|\mathcal C(W_i A)\|_{\rm HS}^2\le
 \ell_i\operatorname{Tr}(A^2D_i)+\frac{6m_i}{\ell_i+1}\theta .\tag{6}
$$

## Combining the errors

Set
$$
 c_i=t_i/y_i',\quad e_i=3\ell_i c_i^2/4,\qquad
 L_i=\operatorname{Tr}[A(A_s+A_t+(3x_i-1/2)A_i)].
$$
Pair the second identity of (5) with $A$, multiply by $c_i$ and sum. Since $c_i y_i'=t_i$, $\sum_i t_i\alpha_i U_i=U$ and $\nu_i/\alpha_i=(59+p_i)/61$, we obtain
$$
\begin{aligned}
 \sum_i c_i\operatorname{Re}\langle\mathcal C(W_i A),E_i\rangle_{\rm HS}
 &=\sum_i c_i L_i+\operatorname{Tr}(A^2U)-\operatorname{Tr}(A U^2)\\
 &\quad+\tfrac1{183}\operatorname{Re}\operatorname{Tr}(A\Gamma_3(Q)U).
\end{aligned}\tag{7}
$$
Indeed $\sum_i t_i\nu_i\rho_i$ differs from $Q/183$ by a scalar matrix since $\sum_i\rho_i=I$. Every single lift pairs to zero with $A$.

Bound each term on the left of (7) by $e_i\|E_i\|_{\rm HS}^2+c_i^2\|\mathcal C(W_i A)\|_{\rm HS}^2/(4e_i)$. In (6) the coefficient of $\operatorname{Tr}(A^2D_i)$ becomes $1/3$. The first identity in (5) gives
$\sum_i D_i/3=U-\sum_i R_3(X_i)/3\preceq U$.
This absorbs the full $\operatorname{Tr}(A^2U)$ cost.

## Removing the scalar part of the crossing

Use the splitting map $Tz=\sum_a\iota_{e_a}z\otimes e_a$ on three-forms. Put $Y=TAT^*$, $C=B-hI$, and $M=(C\otimes I)(I-TT^*)(C\otimes I)$. By [U, Cancellation and two remaining products],
$$
 T^*T=3I,\quad \|Y\|_{\rm HS}^2=9\theta,\quad
 \operatorname{Tr}(A U^2)=-\operatorname{Tr}(YM),\quad
 \|M\|_{\rm HS}^2=Z .
$$
For clarity, $T^*(C\otimes I)T=U-3hI$ and the term $T^*(C^2\otimes I)T$ pairs to zero with $A$. In the eigenbasis of $B$ anticommutation gives squared block norms $v_i v_j\operatorname{Tr}(\sigma_i\sigma_j)$ for $M$.

Take the partial trace over the one-particle factor. It sends $Y$ to $\mathcal C A=0$ and $TT^*$ to $62I$ since each determinant pair has 62 disjoint one-particle extensions. Thus the partial trace of $M$ is $2C^2$. More generally, in $N$ orbitals the same computation gives $(N-2)I$ for the partial trace of $TT^*$ and still gives $2C^2$ for $M$. The squared norm removed is then $4\operatorname{Tr}(C^4)/N$. In 64 orbitals the orthogonal projection of $M$ onto matrices of the form $D\otimes I$ is $C^2\otimes I/32$. Removing this projection leaves its pairing with $Y$ unchanged and reduces its squared norm by $\operatorname{Tr}(C^4)/16$. For each real $t$, $t^4-(12t-36)t^2=t^2(t-6)^2\ge0$. Therefore
$$
 \operatorname{Tr}(C^4)\ge (12(K-h)-36)V-12R .
$$
Set $\Psi=\Phi$ in rows 2 and 3. In rows 5 through 16 use
$$
 \Psi=\Phi-\big((12(K-h)-36)V-12R\big)/16.
$$
In either case Cauchy gives $|\operatorname{Tr}(A U^2)|\le3\sqrt{\theta\Psi}$. For the other product use $\operatorname{Tr}(A\Gamma_3(Q)U)=\operatorname{Tr}(Y(C\otimes Q))$ [W,U], so its cost involves $\Delta V$. Hence
$$
\begin{aligned}
 |\operatorname{Tr}(A U^2)|&\le3\sqrt{\theta\Psi}\le d\theta+\frac{9\Psi}{4d},\\
 \tfrac1{183}|\operatorname{Tr}(A\Gamma_3(Q)U)|
 &\le\tfrac1{61}\sqrt{\theta\Delta V}\le q\theta+\tfrac{V_*}{4\cdot61^2 q}\Delta .
\end{aligned}
$$
Consequently the following row is nonnegative.
$$
 \sum_i(e_i\epsilon_i-c_i L_i)
 +\left(d+q+\sum_i\tfrac{2m_i}{\ell_i(\ell_i+1)}\right)\theta
 +\frac{9\Psi}{4d}+\frac{V_*\Delta}{4\cdot61^2 q} .\tag{8}
$$
Here $\epsilon_i$ is the linear majorant of $\|E_i\|_{\rm HS}^2$ from [U]. With $G_i$ the unscaled two-removal Gram numerator at $X_i$ [S,Y], $l=\binom{p_s}2+\binom{p_t}2$ and $d'=\binom{64-p_i}2$ take
$$
 \epsilon_i=\frac{\mathbf1^t G_i\mathbf1-(F-f)l^2/d'}{4f}
 -\operatorname{Tr}[J_i(B_s+B_t)]+\operatorname{Tr}[J_i^2 R_2(*X_i)] .
$$
Projection gives $\mathbf1^t G_i\mathbf1\ge F l^2/d'$, justifying the correction since $F\ge f$. The other two terms are exact by norming and the split identity.

For reproducibility write $T_{ij}=\operatorname{Tr}(\rho_i\rho_j)$ and $u_i=p_i-20$. The records use the full expansion $\Delta=\sum_{ij}u_i u_j(T_{ij}-p_i p_j/64)$. The replay first eliminates the third centered density. To return to the recorded coefficients it adds $\sum_i(2u_2u_i-u_2^2)(\sum_j T_{ij}-p_i)$ to the reduced expression. This follows by expanding the square after removing $u_2$ from every weight. The replay checks the identity coefficient by coefficient.

# Exact certificates

Follow the order in [U, Six exact comparisons] with the following specifications.

* Take the five equations for one-body traces and equality of the three squared products, $F-f$ and one. In rows 8, 9, 13, 15 and 16 insert the squared overlap minus one on the equal positions, which vanishes by polarization. Include mixed weights and rectangular projections for $01,02,12$ alternating at each order from zero through the smaller degree.
* Use the allowed two- and three-pair moves of (1) in donor, destination, order and test position order. Take the self-square upper bound $f(r,r,32-2r)-\|X_0^2\|^2$ in position 0 only when $2r\le16$, by [L]. Omit it when $r>8$.
* Take even self weights and the last self projections above $p_1$ through $p_2$. Take the square projection Grams on the first two positions at order one, all three from two through $p_0$, then the last two through $p_1$. Use the compressed order-two and full order-four and order-six removal Grams. Their higher multiplication bounds involve $(j_i,q,32-j_i-q)$. Use [L] for $j_i+q\le16$. Otherwise $q=2$ or $3$, covered by the four- and six-particle results in [B6].
* Take the centered joint Grams, five trace sandwiches per position and permitted one-pair sandwiches in increasing donor order. Insert the case rows specified below. End with the uncentered mean sandwich at $H$ and the cubic comparison from (2) at $p_*=\sum_i\binom{j_i}2/(3\binom{32}2)$ [A].

There are 107 records. Rows 0, 1 and 4 each have a single record with no additional test. In every other row work through the listed stages in order. At a stage use five separate records, one for each of
$$
 \operatorname{Tr} B_0^2-b_0^*,\quad
 \operatorname{Tr} B_1^2-b_1^*,\quad
 \operatorname{Tr} B_2^2-b_2^*,\quad V-V_*,\quad R-R_* .
$$
At the first stage insert only the indicated test. At every later stage insert (8) with the **preceding** stage's constants immediately before the test. The records rule out nonnegativity of each test separately, establishing all five bounds before using (8) with the current constants. Finally take one record with only (8) at the last stage. This gives 16 records in row 12, 11 each in rows 15 and 16, and six in the other rows with stages.

For each record $[D',J',Y']$ in $\mathcal R$ multiply entries of $Y'$ outside the index list $J'$ by $D'$. The first five prices are unrestricted. All others give lower triangles with off-diagonal products counted twice. Both checks require every scalar price after the equations to be positive and every matrix of prices to be positive definite. The table gives the record count and the sizes for the first record. For a record with two added rows increase the numbers of prices, positive blocks and pivots by one each. The number of cancellations stays fixed.
$$
\begin{array}{r|r|rrrr}
 z&\text{records}&\text{prices}&\text{positive blocks}&\text{pivots}&\text{cancellations}\\\hline
0&1&816&215&379&112\\
1&1&819&216&380&114\\
2&6&829&224&388&116\\
3&6&859&232&401&118\\
4&1&846&221&392&114\\
5&6&832&225&391&116\\
6&6&835&226&392&118\\
7&6&844&233&399&120\\
8&6&871&238&409&122\\
9&6&860&229&402&118\\
10&6&865&232&405&120\\
11&6&853&238&406&122\\
12&16&879&242&415&124\\
13&6&878&239&414&124\\
14&6&891&250&425&126\\
15&11&901&258&433&128\\
16&11&949&262&449&130
\end{array}
$$
Every coefficient including the constant vanishes. All terms after the equations are nonnegative in the case tested, and the price on one is strictly positive. This excludes a nonpaired maximum in each row and proves the theorem.

## Reproduction

Use Python 3.10+ with assertions enabled, keeping **all64.json.gz** compressed and earlier modules in place. The first two commands check all records in raw traces and transfer coordinates, including the scalar estimates. The next two commands run the latter separately. The final three test dependencies, spectra, error detection, the scalar subtraction on small complex examples and the common identity from [U]. The last two commands need NumPy. gmpy2 is optional for speed.

~~~sh
python3 -B verifyall64.py
python3 -B replayall64.py
python3 -B verifyaffine64.py
python3 -B replayaffine64.py
python3 -B checkall64.py
python3 -B checkcross64.py
python3 -B checkcommon60.py
~~~

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477), [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), [#8576](https://github.com/OpenRSI-Foundation/physics-commons/issues/8576) and [#8624](https://github.com/OpenRSI-Foundation/physics-commons/issues/8624), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/mean56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/edges30.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/cov56.pdf).
* [D] [Every even split at 34 particles in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/sharp56.pdf).
* [Y] [All even cuts of 34 fermions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/full58.pdf), [#8646](https://github.com/OpenRSI-Foundation/physics-commons/issues/8646).
* [B8] [Eight-particle reductions through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/band8.pdf).
* [O] [Conditional mean spectrum and direction bounds](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/complete30.pdf).
* [M] [All even reductions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/all58.pdf), [#8664](https://github.com/OpenRSI-Foundation/physics-commons/issues/8664).
* [N] [All even reductions of 34 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/full60.pdf), [#8679](https://github.com/OpenRSI-Foundation/physics-commons/issues/8679).
* [B] [Sharp balanced Yang pairing in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/balanced60.pdf).
* [W] [Every even cut of 36 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/cuts36.pdf), [#8741](https://github.com/OpenRSI-Foundation/physics-commons/issues/8741).
* [P] [The 0.8 percent estimate and the sharp (8,11,11) case](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/cuts38.pdf), [#8765](https://github.com/OpenRSI-Foundation/physics-commons/issues/8765).
* [B6] [Six-particle reductions in every even dimension](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/spectrum.pdf).
* [U] [Every even reduction in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/all60.pdf), [#8794](https://github.com/OpenRSI-Foundation/physics-commons/issues/8794).
* [T] [Every even cut of 34 fermions in 62 orbitals](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/full62.pdf), [#8837](https://github.com/OpenRSI-Foundation/physics-commons/issues/8837).
* [J] [Every even reduction in 62 orbitals](https://github.com/DelicateNorman/pc-90157/blob/dbf875b1de78d4b93ab0a3bd94c4f6d5f8f03739/all62.pdf), [#8849](https://github.com/OpenRSI-Foundation/physics-commons/issues/8849).
