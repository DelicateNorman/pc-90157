---
title: "Yang pairing in 66 orbitals with four remaining triples and a uniform 3 percent bound"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Use ordinary exterior multiplication on $\mathbb C^{66}$ with increasing determinants orthonormal and inner product linear in its second argument. For a unit $2n$-form $Z$ let $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ for $|I|=h$, $|J|=2n-h$. Put $R_h(Z)=Z[h]Z[h]^*$, of trace $\binom{2n}h$.

**Theorem.** Let $1\le k<n<33$ and write $j$ for the sorted triple of $k,n-k,33-n$. Set
$$
 f=\binom nk\binom{33-n+k}k\bigg/\binom{33}k,\qquad
 M=\max_{\|Z\|=1,\ \deg Z=2n}\lambda_{\max}(R_{2k}(Z)).
$$
Then $M=f$ except possibly in rows 13, 16, 17 and 19 below, where $f\le M<\gamma f$. In particular the proposed value holds at every even cut through 36 particles and from 50 particles in this dimension. We allow arbitrary complex competitors. Among the four strict upper bounds the largest multiplier is $103/100$, in the $20/20$ and $20/26$ formulations.

A split $a/b$ means $2n=a+b$ and $2k=a$ or $b$. The 20 rows cover 55 unordered splits. The last column counts moves of orders one, two and three in (1). The column $f$ gives the paired trial value throughout.
$$
\begin{array}{c|c|l|r|r|c}
 z&j&\text{splits}&f&\gamma&\text{moves}\\\hline
0&(5,12,16)&10/24,\ 10/32,\ 24/32&10493301/19778&1&(3,3,3)\\
1&(6,11,16)&12/22,\ 12/32,\ 22/32&1499043/1798&1&(3,3,3)\\
2&(7,10,16)&14/20,\ 14/32,\ 20/32&18059899/16182&1&(3,3,4)\\
3&(8,9,16)&16/18,\ 16/32,\ 18/32&6946115/5394&1&(4,4,4)\\
4&(5,13,15)&10/26,\ 10/30,\ 26/30&5534928/9889&1&(3,4,4)\\
5&(6,12,15)&12/24,\ 12/30,\ 24/30&8994258/9889&1&(3,3,4)\\
6&(7,11,15)&14/22,\ 14/30,\ 22/30&1142128/899&1&(3,3,3)\\
7&(8,10,15)&16/20,\ 16/30,\ 20/30&1389223/899&1&(3,4,4)\\
8&(9,9,15)&18/18,\ 18/30&22227568/13485&1&(4,4,4)\\
9&(5,14,14)&10/28,\ 28/28&5633766/9889&1&(4,4,4)\\
10&(6,13,14)&12/26,\ 12/28,\ 26/28&9389610/9889&1&(4,4,4)\\
11&(7,12,14)&14/24,\ 14/28,\ 24/28&13562770/9889&1&(3,4,4)\\
12&(8,11,14)&16/22,\ 16/28,\ 22/28&1564935/899&1&(3,3,5)\\
13&(9,10,14)&18/20,\ 18/28,\ 20/28&26395237/13485&203/200&(4,4,4)\\
14&(7,13,13)&14/26,\ 26/26&41731600/29667&1&(4,4,4)\\
15&(8,12,13)&16/24,\ 16/26,\ 24/26&18257575/9889&1&(4,4,4)\\
16&(9,11,13)&18/22,\ 18/26,\ 22/26&5842424/2697&201/200&(2,5,4)\\
17&(10,10,13)&20/20,\ 20/26&184766659/80910&103/100&(4,4,6)\\
18&(9,12,12)&18/24,\ 24/24&66457573/29667&1&(2,2,6)\\
19&(10,11,12)&20/22,\ 20/24,\ 22/24&66457573/26970&2007/2000&(3,4,4)
\end{array}
$$
In the 16 displayed rows with $\gamma=1$, equality holds exactly for the normalized pairing powers
$\omega^n/(n!\sqrt{\binom{33}n})$, $\omega=\sum_{i=1}^{33} e_{2i-1}e_{2i}$, up to phase and orbital unitaries. This is a partial result for [Q]. See [F] for the leading asymptotics.

## Volume and order of proof

Let brackets extract the unit volume coefficient, with signed conjugate complementation determined by $\langle *A,B\rangle=[AB]$. For positive half-degrees $j$ summing to 33 write
$$
 F_j=\max |[X_0X_1X_2]|^2,\qquad
 f(j)=\frac{\prod_i(33-j_i)!}{33!\prod_i j_i!},
$$
with unit inputs of degrees $p_i=2j_i$. Norming both sides of the split, with $*Z$ in the remaining position, gives $F_{(k,n-k,33-n)}$ for the maximum at $2n,2k$. Each maximizing state extends to such a maximizing triple. The paired inputs in one frame attain $f(j)$ by counting. Complementation preserves paired powers up to phase and complementary degree.

Order the 91 sorted triples by the sum of their two smallest entries and then by their minimum $r=j_0$. For sum at most 16 use [L]. For minimum at most four use [B6,B8] and the two- and four-particle theorems cited there. The balanced case $(11,11,11)$ is [G]. These results give 71 exact values. Set $\gamma=1$ on them. We handle the other 20 triples in table order, giving 87 exact values in total, or 475 of the 496 ordered choices of $(n,k)$.

Write $F=F_j$, $f=f(j)$ and $f_0=\gamma f$ for the current row. In the four exceptional rows argue by contradiction from $F\ge f_0$. This forces a nonpaired maximum since $f_0>f$. In the other rows $F\ge f_0=f$ always, and it suffices to exclude a nonpaired maximum, including a tie.

Suppose there is a nonpaired maximizing triple, meaning that its inputs are not simultaneously paired in one common frame up to phases. No slot can be paired. Indeed with one paired slot and remaining half-degrees $a,b$ the singular values of the volume pairing divided by $\sqrt f$ on the primitive levels $l$ are
$\sqrt{\binom al\binom bl/(\binom{33-a}l\binom{33-b}l)}$ [I,M]. Only the paired lines at $l=0$ give one. For two equal degrees fix the remaining slot and polarize in the equal ones. The identity $4AB=(A+B)^2-(A-B)^2$ and the parallelogram law show that some normalized diagonal input still attains the maximum. Its fixed slot remains nonpaired. Use this triple in rows 8, 9, 14, 17 and 18. Choose phases to give positive volume. Write
$$
 \rho_i=R_1(X_i),\qquad B_i=R_2(X_i),\qquad B=\tfrac13\sum_i B_i.
$$
Norming and the one-body identity [A] give $X_s X_t=\sqrt F\,*X_i$ at distinct positions $i,s,t$ and $\sum_i \rho_i=I$.

Two different normalizations enter the proof. Norming gives the actual value $F$, while the contradiction hypothesis supplies the lower bound $f_0$. For a transfer we compare the ratio of two actual maxima and can cancel a common upper factor as follows.

Use the moves $j'=j+q(e_c-e_a)$, $a\ne c,\ q=1,2,3$, for which the sorted destination is earlier in the stated order or identical, subject also to $\gamma(j')\le\gamma(j)$. Then
$$
 R_{2q}(X_a)\preceq[f(j')/f]R_{2q}(*X_c). \tag{1}
$$
Indeed for a $2q$-form $g$, with $t$ the remaining position,
$F\|\iota_g X_a\|^2=\|g X_c X_t\|^2\le F_{j'}\|g X_c\|^2$,
where $\iota_g$ is adjoint multiplication. On permutations use $F_{j'}=F$. Otherwise use $F_{j'}\le\gamma(j')f(j')$ and $F\ge\gamma(j)f$, so the ratio is at most $f(j')/f$. In particular, row 16 omits destinations in row 13. Rows 18 and 19 omit destinations in rows 13, 16 and 17. No exact case uses a nonsharp destination. Only row 17 uses earlier nonsharp estimates, from rows 13 and 16.

# Mean spectrum

For decreasing eigenvalues $y_i$ of $B$ we use
$$
 y_1<H=\sum_i j_i(34-j_i)/99-b,\qquad
 \sum_i(y_i-x)_+\le H-x .\tag{2}
$$
Use [K, Mean spectrum] and the earlier [T] with the following data. Read the 20 groups $[v,\mathcal T,\mathcal B,W_*,\mathcal R]$ in **all66.json.gz** in order of $z$. Positions and certificate indices are zero-based. All decimals are exact. The tables are transcribed in **tables66.py**. Divide the integers in $v$ by $10^9$ to obtain $\sigma$ and the three paired amplitude caps $\eta_i$ of [S]. The simultaneous overlap tree $\mathcal T$ [I] bounds the sum of their actual squared amplitudes by $P$ in every common frame. The counts give null leaves and remaining quadratic tests. The six caps in $W_*$ for $R_2(*X_i)$ then $B_i$ pass the tests of [S]. The first two use II, the third uses I in rows 0 to 8 and II elsewhere, the next two use III and the last uses I in rows 0 to 3 and III elsewhere.
$$
\begin{array}{c|c|c|c|rr|rr}
 z&\sigma&\eta&P&\text{null}&\text{tests}&b&x\\\hline
0&.740672329&(.796,.608,.565)&.605&18&175&.438&1.46\\
1&.702113022&(.747,.600,.532)&.525&45&484&.472&1.38\\
2&.672214062&(.701,.607,.510)&.500&41&364&.501&1.33\\
3&.655298575&(.660,.628,.499)&.485&29&346&.513&1.30\\
4&.737797434&(.797,.593,.572)&.605&18&156&.447&1.41\\
5&.695856552&(.747,.580,.539)&.525&25&275&.495&1.32\\
6&.660128155&(.700,.580,.514)&.465&47&522&.536&1.27\\
7&.634595477&(.657,.594,.499)&.440&55&571&.556&1.23\\
8&.625000001&(.620,.620,.494)&.428&86&784&.568&1.22\\
9&.736842107&(.797,.581,.581)&.595&18&160&.454&1.40\\
10&.692703149&(.747,.562,.549)&.520&22&256&.508&1.30\\
11&.652575728&(.699,.557,.524)&.450&60&554&.553&1.23\\
12&.619207914&(.654,.565,.506)&.415&50&587&.574&1.17\\
13&.598617446&(.615,.584,.496)&.388&99&1176&.594&1.15\\
14&.650000001&(.699,.538,.538)&.450&39&496&.556&1.21\\
15&.610840943&(.653,.539,.520)&.410&49&465&.580&1.14\\
16&.579056943&(.611,.551,.506)&.368&88&875&.601&1.10\\
17&.565217393&(.575,.575,.501)&.362&95&776&.611&1.09\\
18&.571428573&(.609,.525,.525)&.372&55&522&.603&1.08\\
19&.539405522&(.569,.540,.514)&.344&85&777&.614&1.06
\end{array}
$$

For any unit eigenmode $g$ of $B$ at $u\ge1/3$,
$$
 R_1(g)\preceq G_\tau(u)I,\qquad
 \tau=1-\frac2{34-r},\qquad
 G_\tau(u)=\frac{1/3+\tau u}{1/2-u+(3/2+3\tau)u^2}.
$$
Indeed for a canonical pair of coefficient $a\ge0$ the occupation inequality of [N,U] uses at most $34-j_i\le34-r$ eligible pairs after the two removals. Summing with $\sum_i\rho_i=I$ and applying Cauchy gives $(3u-1)^2a^2/2+9\tau u^2 a^2\le1-a^2+3\tau u$, as required. The denominator is positive. Differentiation shows that $G_\tau$ decreases above $1/3$ and $uG_\tau$ decreases above $x$.

If $y_1\ge H$, the decreasing canonical pair coefficients of a top mode multiplied by $\sqrt{y_1}$ are individually at most $\sqrt{HG_\tau(H)}$. For $n'=33-d$ the square of the sum of their first $n'$ terms is bounded by the mean removal expectation on the corresponding unnormalized partial pairing sum. Apply the seven prefix comparisons of [Y,W] to $\mathcal B$ at $d=0,\ldots,6$. With $w$ outside particles take active primitive degree $l$ of the same parity from zero through $\min(2j_i-w,2n'-2j_i+w)$. For $a'=j_i-(w+l)/2,\ t=n'-l-a'$ the gain is $a'(t+1)$ and the move coefficients are
$$
 \frac{\mathbf1_{i=a}\binom{a'}q\binom{t+q}q-
 \mathbf1_{i=c}(f(j')/f)\binom tq\binom{a'+q}q}{\binom{n'}q}.
$$
Use four mass and outside prices, six paired charges with $\beta=\binom{n'}{a'}/\binom{33}{j_i}$ at $l=0$, then the allowed moves of orders one and two, in increasing $(q,a,c)$ order. Divide the basic prices by $10^9$.

In the indicated columns replace the basic test by the norming trees of [D,Y]. Keep the full upper cutoff $\min(2j_i-w,2n'-2j_i+w)$ also in the trees. The degree 32 input in rows 0 to 3 exceeds $n'$ at $d=2,3,4$, and degree 30 in rows 4 to 8 exceeds $n'$ at $d=4$. The decomposition remains valid. A primitive $l$-form occurs at raising index $a'$ exactly when $0\le a'\le n'-l$, since its divided lift has squared norm multiplier $\binom{n'-l}{a'}$. Thus omitted components are zero. All tested $l=0,1$ positions of the correct parity remain present. For any triple of components in [D, (3)] the total raising index still equals $n'-D$ with $D$ the larger of the two other primitive degrees. The proof there only uses the divided powers on the surviving strings. The derivative tests use $l=0$ components and the same norming estimate on the remaining terms. Use the present $j,\eta,P$. In [D, (3)] divide the squared couplings by $\widehat f=41f/40$ in row 17 and $\widehat f=f$ elsewhere, in place of the original denominator $f$. Indeed $F\ge f_0\ge\widehat f$. The paired terms on the right in [D, (5)] use the same scaling, retaining their relative phase and ratio. This bounds the norm of their sum since the coefficients are enlarged by the same positive factor. Recompute the reciprocal product $r_i$ of [D] with these coefficients. Formula (1) continues to use $f(j')/f$.

Use three prices per tested component and the 40 additional derivative prices at $d=2,3$ with tangents at $P/3,2P/5,9P/20,P/2$ and derivative ratio $(n'+1-j_t)/(n'+1-j_s)$. The split, coupling and price divisors are $10^4,10^{14},10^{11}$.
$$
\begin{array}{c|rrrr|rr|r}
 z&d=1&2&3&4&\text{leaves}&\text{pivots}&\text{basic checks}\\\hline
0&204.27&199.91&192.24&180.49&59&9286&659\\
1&207.04&202.90&195.52&183.58&63&8584&659\\
2&209.49&205.26&197.31&185.64&56&9098&659\\
3&210.76&206.54&198.34&186.68&33&5503&659\\
4&206.21&201.88&193.69&181.99&49&7019&675\\
5&209.79&205.50&197.23&185.57&57&9107&675\\
6&212.16&207.90&199.49&187.96&106&17275&675\\
7&213.84&209.56&200.78&189.48&104&17626&675\\
8&214.29&209.89&200.88&189.87&185&32326&675\\
9&206.68&202.34&193.97&182.24&88&14730&682\\
10&211.02&206.62&197.89&186.27&93&16056&683\\
11&213.94&209.51&201.10&189.36&104&17268&683\\
12&216.10&211.79&203.22&191.42&104&17406&683\\
13&216.99&212.61&203.37&192.43&153&26574&683\\
14&214.65&210.25&201.55&189.82&96&17016&684\\
15&217.35&213.03&204.25&192.38&86&14688&684\\
16&218.67&214.38&205.45&193.94&94&17394&684\\
17&219.10&214.82&205.12&194.32&136&25392&684\\
18&219.44&215.13&205.60&194.42&90&15360&684\\
19&220.30&216.01&206.48&195.48&84&15870&684
\end{array}
$$
These are caps on squares of prefix sums. Retain basic tests at $d=0,5,6$. In particular the $d=4$ calculation uses the outside squared costs $3/2$ for $(2,2,4)$ and $4/3$ for $(2,3,3)$ and their permutations [D]. First lower each prefix bound to the minimum over itself and all longer prefixes, valid by nonnegativity. The least concave nondecreasing majorant of the resulting bounds has squared increments summing to less than $H-.002$ in every row. Summation by parts against the decreasing coefficients and Cauchy contradict $y_1\ge H$ [D].

If $s\ge2$ modes above $x$ have sum $T\ge H+(s-1)x$, put $J=T+s/3$. The orbital inequality [A,C] requires
$$
 3T^2/33+3J^2/66\le T+s/9+s(T+J)/33+(C_s-s^2/33)/4,
$$
where $C_2=3G_\tau((H+x)/2)+G_\tau(x)$ and $C_s=s^2G_\tau(x)$ otherwise. At $s=2$ the left minus right has positive value and derivative at $H+x$. For $s\ge3$ all six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The replay uses the sharper [C] estimate for each possible count through 2145. This proves (2).

# A common estimate with two variable moments

Use [K, A common estimate with two variable moments], including the scalar projection on the one-particle factor. The key changes are the dimension, the bounds on odd purities and the use of $f_0$ at the nonsharp endpoints. Letters a through d indicate successive stages within a row. Let $\mathcal C T=\sum_a\iota_{e_a} T L_{e_a}$ with $L_g$ left multiplication, and $\mathcal D$ its Hilbert--Schmidt adjoint.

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
1&6.69&(28,87,192)&50&33&(96,431,1107)&251&3.812&1.540\\
2&6.75&(38,77,199)&54&49&(145,344,1127)&312&3.857&1.908\\
3&6.77&(49,63,199)&52&55&(206,274,1127)&312&3.554&2.053\\
5&6.75&(28,105,168)&52&44&(96,544,931)&280&3.723&1.752\\
6&6.81&(38,91,175)&56&55&(145,441,950)&338&3.955&1.989\\
7&6.85&(49,80,178)&57&71&(206,351,958)&398&3.918&2.359\\
8a&6.87&(63,63,182)&59&82&(274,274,969)&452&3.885&2.481\\
8b&6.87&(55,55,170)&53&41&(256,256,936)&267&3.530&1.634\\
8c&6.87&(51,51,170)&51&23&(247,247,936)&213&3.350&1.208\\
8d&6.87&(51,51,164)&49&16&(247,247,920)&189&3.282&1.104\\
10&6.78&(28,126,147)&54&49&(96,668,794)&303&3.853&1.826\\
11&6.86&(38,108,154)&57&66&(145,552,813)&375&3.965&2.197\\
12&6.92&(52,98,161)&61&82&(212,457,831)&460&4.096&2.403\\
13a&6.94&(70,91,168)&66&115&(289,374,849)&626&3.918&2.723\\
13b&6.94&(58,73,147)&57&53&(263,335,794)&325&3.890&1.848\\
14&6.87&(38,129,129)&59&71&(145,675,675)&403&4.051&2.162\\
15&6.95&(52,122,140)&64&99&(212,586,704)&543&4.256&2.545\\
16a&7.00&(78,121,154)&76&165&(305,508,738)&906&4.329&2.862\\
16b&7.00&(63,97,134)&61&76&(274,455,688)&426&4.090&2.195\\
16c&7.00&(57,87,121)&57&49&(261,431,654)&308&3.898&1.696\\
17a&7.01&(94,94,161)&82&198&(380,380,755)&1124&4.703&3.113\\
17b&7.01&(73,73,130)&61&67&(335,335,678)&393&4.077&2.011\\
17c&7.01&(68,68,117)&55&35&(323,323,643)&257&3.708&1.373\\
17d&7.01&(63,63,109)&49&10&(311,311,621)&176&3.251&.849\\
18&7.01&(80,129,126)&77&170&(309,603,596)&915&4.439&2.750\\
19a&7.04&(106,125,140)&86&221&(404,517,628)&1237&4.936&3.036\\
19b&7.04&(79,97,109)&61&82&(348,455,554)&437&3.981&2.152\\
19c&7.04&(71,84,95)&55&41&(330,424,517)&268&3.736&1.468
\end{array}
$$
We claim
$$
 Z=\operatorname{Tr}\left(\mathcal C((B-hI)^2)\right)^2
 \le \Phi=S+s_V(V-V_*)+s_R(R-R_*) .\tag{3}
$$
In a unit eigenbasis of $B$ write $\sigma_i$ for the one-body matrix of the mode at $y_i$, $v_i=(y_i-h)^2$. Then $Z=\sum_{i,j}v_iv_j\operatorname{Tr}(\sigma_i\sigma_j)$. Set $\kappa=(2j_2-1)/3$. The scalar parameters are as follows.
$$
\begin{array}{c|rrrrr}
 z&100s&10^5a&10^5b&10^5c&10^5D\\\hline
1&36&3949&355&1258&4746\\
2&36&3702&320&1242&4320\\
3&36&3632&335&1233&4535\\
5&36&3704&317&1242&4292\\
6&36&3599&286&1226&3915\\
7&36&3516&279&1213&3835\\
8a&40&3540&327&1042&4530\\
8b&36&3507&306&1202&4215\\
8c&36&3512&322&1199&4424\\
8d&36&3525&369&1191&5042\\
10&36&3618&284&1237&3867\\
11&36&3506&262&1212&3619\\
12&40&3504&292&1031&4093\\
13a&48&3567&344&789&4884\\
13b&36&3457&260&1184&3635\\
14&40&3543&286&1047&3990\\
15&44&3517&302&895&4286\\
16a&60&3633&356&560&5202\\
16b&40&3451&271&1009&3848\\
16c&36&3421&243&1165&3429\\
17a&64&3654&355&509&5227\\
17b&40&3443&271&1007&3851\\
17c&36&3416&255&1160&3597\\
17d&36&3433&316&1150&4430\\
18&64&3656&353&509&5203\\
19a&72&3704&358&424&5372\\
19b&44&3461&296&872&4253\\
19c&36&3396&238&1152&3382
\end{array}
$$
Put $r_0(u)=1$ up to $s$ and $1-u(u-s)/(u-h)^2$ above it. This is nonnegative and nonincreasing. We have $\mathcal C B=\sum_i(p_i-1)\rho_i/3\preceq \kappa I$ and $\mathcal C I=65I$. Since $r_0(u)(u-h)^2\le h^2+(s-2h)u$,
$$
 C_0=\sum_i r_0(y_i)v_i\sigma_i\preceq LI,\qquad
 L=65h^2+\kappa(s-2h) .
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

For each position let $A_i$ be the orthogonal projection of $R_3(X_i)$ onto $\ker\mathcal C$. Divide the four data columns by $10^5$ to get $x_i,y_i',d,q$, respectively.
$$
\begin{array}{c|c|c|rr}
 z&x&y'&d&q\\\hline
1&(21969,27992,24848)&(23674,9700,7214)&234598&1622\\
2&(23185,26524,23427)&(18163,11174,7485)&198798&3592\\
3&(24532,25541,22456)&(13206,11564,8879)&156893&1453\\
5&(21498,27480,25492)&(23505,8953,7815)&218892&1621\\
6&(22192,26030,23915)&(20131,10296,7827)&244094&3367\\
7&(23378,25070,22664)&(14556,11024,9489)&205182&1002\\
8a&(24309,24309,22446)&(12053,12053,9248)&152210&211\\
8b&(24304,24304,22453)&(12092,12092,9219)&127599&224\\
8c&(24299,24299,22459)&(12116,12116,9191)&117773&227\\
8d&(24292,24292,22459)&(12150,12150,9184)&110686&138\\
10&(21003,26825,26115)&(25017,8603,8422)&251573&2188\\
11&(21676,25525,24457)&(20696,9484,8252)&291434&3798\\
12&(22580,24607,23196)&(15665,10354,9182)&250523&760\\
13a&(23234,23853,22520)&(13077,11747,9885)&240163&194\\
13b&(23240,23845,22532)&(13062,11815,9826)&197599&120\\
14&(21370,24993,24993)&(21780,8725,8725)&391516&4681\\
15&(22218,24206,23709)&(16101,9604,9313)&199171&1621\\
16a&(22670,23391,22805)&(13089,11630,10106)&311110&449\\
16b&(22682,23376,22795)&(13014,11675,10196)&258896&353\\
16c&(22696,23378,22800)&(12918,11636,10186)&238582&338\\
17a&(23190,23190,22719)&(11279,11279,9615)&265521&271\\
17b&(23177,23177,22721)&(11387,11387,9646)&162479&120\\
17c&(23170,23170,22720)&(11428,11428,9662)&132948&120\\
17d&(23161,23161,22715)&(11475,11475,9693)&105129&120\\
18&(22699,23219,23219)&(11879,10472,10472)&257013&1248\\
19a&(22829,22817,22645)&(10964,11540,11071)&288704&272\\
19b&(22801,22807,22665)&(11054,11538,10959)&220965&139\\
19c&(22854,22854,22717)&(10738,11288,10730)&172695&120
\end{array}
$$
Write $U_i=\mathcal D B_i,\ U=\mathcal D B$ and define
$$
\begin{gathered}
 \ell_i=62-p_i,\qquad \alpha_i=1-\frac{p_i-2}{62},\qquad
 \nu_i=1-\frac{(p_i-1)(p_i-2)}{62\cdot63},\\
 t_i=\frac1{3\alpha_i},\quad A=\sum_i t_iA_i,\quad
 \theta=\operatorname{Tr} A^2,\quad
 Q=\sum_i(p_i-20)(\rho_i-p_i I/66),\quad\Delta=\operatorname{Tr} Q^2 .
\end{gathered}
$$
Let $W_i$ be multiplication by $X_i$ on three-forms, $D_i=W_i^*W_i$, and $\Gamma_j$ summed one-body action. For the other slots $s,t$ use the error map on two-forms
$$
 J_i=x_iI+y_i'B,\qquad
 E_i g=\frac{*((\iota_g X_s)X_t+(\iota_g X_t)X_s)}{2\sqrt F}-(J_i g)X_i.
$$
We use
$$
\begin{aligned}
 D_i&=I-\Gamma_3(\rho_i)+U_i-R_3(X_i)
       =\mu_i I-\nu_i\Gamma_3(\rho_i)+\alpha_i U_i-A_i,\\
 W_i^*\mathcal D E_i&=R_3(X_s)+R_3(X_t)+D_i[(1/2-3x_i)I-y_i' U].
\end{aligned}\tag{5}
$$
These are the identities of [U] specialized to 66 orbitals. The first uses $\mathcal C R_3(X_i)=(p_i-2)B_i$, $\mathcal C U_i=62 B_i+(p_i-1)\Gamma_2(\rho_i)$ and $\mathcal C\Gamma_3(\rho_i)=63\Gamma_2(\rho_i)+p_i I$. The scalar $\mu_i$ drops out on testing with $A$. The second follows from the cyclic removal identity [Y, proof of (7)], which uses even parity and norming, and $\mathcal D J_i=3x_iI+y_i'U$.

## Contraction costs

For a unit odd $n'$-form $T$ use [Y,W] to bound $\operatorname{Tr}R_3(T)^2$. The self traces are simultaneous averages over odd $j=1,3,\ldots,n'$ of
$$
 P_l(j)=\sum_a(-1)^a\binom{n'-j}a^2\binom j{l-a}.
$$
Parity follows from $P_{n'}(j)=(-1)^{n'-j}$ and the top self trace one. Maximize $P_3+\lambda(P_1-(n')^2/66)$ over those $j$, using $\operatorname{Tr}R_1(T)^2\ge(n')^2/66$. The checks use transfer inversion and the explicit formula, respectively.
$$
\begin{array}{c|rrrrr}
 n'&13&15&17&19&21\\\hline
 \lambda&4&49/6&85/6&97/6&85/6\\
 \text{bound}&10816/33&24185/44&340085/396&470345/396&67445/44\\\hline
 n'&23&25&27&29&31\\\hline
 \lambda&24&33&38&39&239/6\\
 \text{bound}&23437/11&5625/2&38844/11&94337/22&2039335/396
\end{array}
$$
At $n'=33$ take $\lambda=335/6$, giving $25509/4$.
At $n'=p_i+1$ the bound times $b_i^*$ is strictly below $m_i^2$. Thus by split transposition and Cauchy, $\operatorname{Tr}(R_{p_i-2}(X_i)R_{p_i-2}(T))\le m_i$. Applying the adjoint to $T$ gives the same upper bound on the squared norm of the map $(z_I)\mapsto\sum_{|I|=2} z_I(\iota_{e_I}X_i)$ on families of three-forms [U]. Since $\mathcal C A=0$,
$$
 \tfrac12\mathcal C^2(W_i A)e_a=\sum_{|I|=2}A(e_I e_a)(\iota_{e_I}X_i).
$$
The sum of squared norms over $a$ is at most $3m_i\theta$. For $j=0,1,2,3$ the contraction factors on strings starting at input degree $j$ satisfy
$$
 (3-j)(64-p_i-j)\le\ell_i+\frac2{\ell_i+1}\binom{3-j}2\binom{65-p_i-j}2 .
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
Pair the second identity of (5) with $A$, multiply by $c_i$ and sum. Since $c_i y_i'=t_i$, $\sum_i t_i\alpha_i U_i=U$ and $\nu_i/\alpha_i=(61+p_i)/63$, we obtain
$$
\begin{aligned}
 \sum_i c_i\operatorname{Re}\langle\mathcal C(W_i A),E_i\rangle_{\rm HS}
 &=\sum_i c_i L_i+\operatorname{Tr}(A^2U)-\operatorname{Tr}(A U^2)\\
 &\quad+\tfrac1{189}\operatorname{Re}\operatorname{Tr}(A\Gamma_3(Q)U).
\end{aligned}\tag{7}
$$
Indeed $\sum_i t_i\nu_i\rho_i$ differs from $Q/189$ by a scalar matrix since $\sum_i\rho_i=I$. Every single lift pairs to zero with $A$.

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

Take the partial trace over the one-particle factor. It sends $Y$ to $\mathcal C A=0$ and $TT^*$ to $64I$ since each determinant pair has 64 disjoint one-particle extensions. Thus the partial trace of $M$ is $2C^2$. More generally, in $N$ orbitals the same computation gives $(N-2)I$ for the partial trace of $TT^*$ and still gives $2C^2$ for $M$. The squared norm removed is then $4\operatorname{Tr}(C^4)/N$. In 66 orbitals the orthogonal projection of $M$ onto matrices of the form $D\otimes I$ is $C^2\otimes I/33$. Removing this projection leaves its pairing with $Y$ unchanged and reduces its squared norm by $2\operatorname{Tr}(C^4)/33$. For each real $t$, $t^4-(12t-36)t^2=t^2(t-6)^2\ge0$. Therefore
$$
 \operatorname{Tr}(C^4)\ge (12(K-h)-36)V-12R .
$$
Consequently, using
$$
 \Psi=\Phi-\tfrac{2}{33}\big((12(K-h)-36)V-12R\big),
$$
Cauchy gives $|\operatorname{Tr}(A U^2)|\le3\sqrt{\theta\Psi}$. For the other product use $\operatorname{Tr}(A\Gamma_3(Q)U)=\operatorname{Tr}(Y(C\otimes Q))$ [W,U], so its cost involves $\Delta V$. Hence
$$
\begin{aligned}
 |\operatorname{Tr}(A U^2)|&\le3\sqrt{\theta\Psi}\le d\theta+\frac{9\Psi}{4d},\\
 \tfrac1{189}|\operatorname{Tr}(A\Gamma_3(Q)U)|
 &\le\tfrac1{63}\sqrt{\theta\Delta V}\le q\theta+\tfrac{V_*}{4\cdot63^2 q}\Delta .
\end{aligned}
$$
Consequently the following row is nonnegative.
$$
 \sum_i(e_i\epsilon_i-c_i L_i)
 +\left(d+q+\sum_i\tfrac{2m_i}{\ell_i(\ell_i+1)}\right)\theta
 +\frac{9\Psi}{4d}+\frac{V_*\Delta}{4\cdot63^2 q} .\tag{8}
$$
Here $\epsilon_i$ is the linear majorant of $\|E_i\|_{\rm HS}^2$ from [U]. With $G_i$ the unscaled two-removal Gram numerator at $X_i$ [S,Y], $l=\binom{p_s}2+\binom{p_t}2$ and $d'=\binom{66-p_i}2$ take
$$
 \epsilon_i=\frac{\mathbf1^t G_i\mathbf1-(F-f_0)l^2/d'}{4f_0}
 -\operatorname{Tr}[J_i(B_s+B_t)]+\operatorname{Tr}[J_i^2 R_2(*X_i)] .
$$
Here and in the removal Grams use [P, Normalization of the Grams]. For the unscaled Gram numerator $G_0$ at order $h'$ let $v$ contain the two binomials $\binom{p_s}{h'},\binom{p_t}{h'}$ and $D'=\binom{66-p_i}{h'}$. Projection off multiplication by $X_i$ gives $G_0-Fvv^t/D'\succeq0$. The replacement
$$
 \frac{G_0-(F-f_0)vv^t/D'}{f_0}-\frac{G_0}{F}
 =\left(\frac1{f_0}-\frac1F\right)
    \left(G_0-\frac F{D'}vv^t\right)\succeq0
$$
preserves positivity in the joint and compressed Grams as well. At order two its quadratic form on the all-ones vector divided by four supplies the majorant above. All other terms of $\epsilon_i$ are exact by norming. Actual removal maps keep the normalizing factor $1/\sqrt F$.

For reproducibility write $T_{ij}=\operatorname{Tr}(\rho_i\rho_j)$ and $u_i=p_i-20$. The records use the full expansion $\Delta=\sum_{ij}u_i u_j(T_{ij}-p_i p_j/66)$. The replay first eliminates the third centered density. To return to the recorded coefficients it adds $\sum_i(2u_2u_i-u_2^2)(\sum_j T_{ij}-p_i)$ to the reduced expression. This follows by expanding the square after removing $u_2$ from every weight. The replay checks the identity coefficient by coefficient.

# Exact certificates

Follow the order in [U, Six exact comparisons] with the following specifications.

* Take the five equations for one-body traces and equality of the three squared products, $F-f_0$ and one. In rows 8, 9, 14, 17 and 18 insert the squared overlap minus one on the equal positions, which vanishes by polarization. Include mixed weights and rectangular projections for $01,02,12$ alternating at each order from zero through the smaller degree.
* Use the allowed two- and three-pair moves of (1) in donor, destination, order and test position order. Take the self-square upper bound $f(r,r,33-2r)-\|X_0^2\|^2$ in position 0 only when $2r\le16$, by [L]. Omit it when $r>8$.
* Take even self weights and the last self projections above $p_1$ through $p_2$. Take the square projection Grams on the first two positions at order one, all three from two through $p_0$, then the last two through $p_1$. Use the compressed order-two and full order-four and order-six removal Grams. Their higher multiplication bounds involve $(j_i,q,33-j_i-q)$. Use [L] for $j_i+q\le16$. Otherwise $q=2$ or $3$, covered by the four- and six-particle results in [B6].
* Take the centered joint Grams, five trace sandwiches per position and permitted one-pair sandwiches in increasing donor order. Insert the case rows specified below. End with the uncentered mean sandwich at $H$ and the cubic comparison from (2) at $p_*=\sum_i\binom{j_i}2/(3\binom{33}2)$ [A].

There are 160 records. Rows 0, 4 and 9 each have a single record with no additional test. In every other row work through the listed stages in order. At a stage use five separate records, one for each of
$$
 \operatorname{Tr} B_0^2-b_0^*,\quad
 \operatorname{Tr} B_1^2-b_1^*,\quad
 \operatorname{Tr} B_2^2-b_2^*,\quad V-V_*,\quad R-R_* .
$$
At the first stage insert only the indicated test. At every later stage insert (8) with the **preceding** stage's constants immediately before the test. The records rule out nonnegativity of each test separately, establishing all five bounds before using (8) with the current constants. Finally take one record with only (8) at the last stage. This gives 21 records each in rows 8 and 17, 16 each in rows 16 and 19, 11 in row 13 and six in every other row with stages.

For each record $[D',J',Y']$ in $\mathcal R$ multiply entries of $Y'$ outside the index list $J'$ by $D'$. The first five prices are unrestricted. All others give lower triangles with off-diagonal products counted twice. Both checks require every scalar price after the equations to be positive and every matrix of prices to be positive definite. The table gives the record count and the sizes for the first record. For a record with two added rows increase the numbers of prices, positive blocks and pivots by one each. The number of cancellations stays fixed.
$$
\begin{array}{r|r|rrrr}
 z&\text{records}&\text{prices}&\text{positive blocks}&\text{pivots}&\text{cancellations}\\\hline
0&1&816&215&379&113\\
1&6&823&220&384&115\\
2&6&832&227&391&117\\
3&6&862&235&404&119\\
4&1&828&223&389&115\\
5&6&832&225&391&117\\
6&6&835&226&392&119\\
7&6&847&236&402&121\\
8&21&874&241&412&123\\
9&1&856&227&400&117\\
10&6&862&231&404&119\\
11&6&847&234&402&121\\
12&6&853&238&406&123\\
13&11&879&242&415&125\\
14&6&875&238&413&123\\
15&6&880&241&416&125\\
16&16&846&245&410&127\\
17&21&898&255&430&129\\
18&6&850&245&412&129\\
19&16&876&249&421&131
\end{array}
$$
Every coefficient including the constant vanishes. All terms after the equations are nonnegative in the case tested, and the price on one is strictly positive. This excludes the assumed nonpaired maximum in each row. It gives the sharp value and stated equality result at $\gamma=1$, and rules out $F\ge\gamma f$ at the four remaining triples.

## Reproduction

Use Python 3.10+ with assertions enabled, keeping **all66.json.gz** compressed and earlier modules in place. The first two commands check all records in raw traces and transfer coordinates, including the scalar estimates. The next two commands run the latter separately. The next two check the order of proof, the paired spectra at the trial values, the Gram scaling and rejection of corrupted certificates and modified endpoint coefficients. The last two run the dimension-independent projection and common identity controls of [K,U] on small complex examples. The last two commands need NumPy. gmpy2 is optional for speed.

~~~sh
python3 -B verifyall66.py
python3 -B replayall66.py
python3 -B verifyaffine66.py
python3 -B replayaffine66.py
python3 -B checkall66.py
python3 -B checkscale66.py
python3 -B checkcross64.py
python3 -B checkcommon60.py
~~~

# References
[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477), [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), [#8576](https://github.com/OpenRSI-Foundation/physics-commons/issues/8576) and [#8624](https://github.com/OpenRSI-Foundation/physics-commons/issues/8624), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/mean56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/edges30.pdf).
* [C] [Four outside orbitals and the 403/400 comparison](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/cov56.pdf).
* [D] [Every even split at 34 particles in 56 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/sharp56.pdf).
* [Y] [All even cuts of 34 fermions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/full58.pdf), [#8646](https://github.com/OpenRSI-Foundation/physics-commons/issues/8646).
* [B8] [Eight-particle reductions through 100 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/band8.pdf).
* [O] [Conditional mean spectrum and direction bounds](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/complete30.pdf).
* [M] [All even reductions in 58 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/all58.pdf), [#8664](https://github.com/OpenRSI-Foundation/physics-commons/issues/8664).
* [N] [All even reductions of 34 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/full60.pdf), [#8679](https://github.com/OpenRSI-Foundation/physics-commons/issues/8679).
* [B] [Sharp balanced Yang pairing in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/balanced60.pdf).
* [W] [Every even cut of 36 fermions in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/cuts36.pdf), [#8741](https://github.com/OpenRSI-Foundation/physics-commons/issues/8741).
* [P] [The 0.8 percent estimate and the sharp (8,11,11) case](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/cuts38.pdf), [#8765](https://github.com/OpenRSI-Foundation/physics-commons/issues/8765).
* [B6] [Six-particle reductions in every even dimension](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/spectrum.pdf).
* [U] [Every even reduction in 60 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/all60.pdf), [#8794](https://github.com/OpenRSI-Foundation/physics-commons/issues/8794).
* [T] [Every even cut of 34 fermions in 62 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/full62.pdf), [#8837](https://github.com/OpenRSI-Foundation/physics-commons/issues/8837).
* [J] [Every even reduction in 62 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/all62.pdf), [#8849](https://github.com/OpenRSI-Foundation/physics-commons/issues/8849).
* [K] [Every even reduction in 64 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/all64.pdf), [#8866](https://github.com/OpenRSI-Foundation/physics-commons/issues/8866).
* [G] [The balanced triple in 66 orbitals](https://github.com/DelicateNorman/pc-90157/blob/69bdc969485641ee87782273d92506cb63e6c0ea/balanced66.pdf).
