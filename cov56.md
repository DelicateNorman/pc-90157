---
title: "A four-orbital covariance bound for Yang pairing in 56 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Let $M(N,h)$ be the largest possible top eigenvalue of the $h$-particle reduction of a unit complex $N$-form in $\mathbb C^{56}$. Use the split $Z[h]_{I,J}=\langle e_I e_J,Z\rangle$ at $|I|=h,|J|=N-h$, linear in $Z$, ordinary exterior multiplication and orthonormal increasing determinants. The reduction is $R_h(Z)=Z[h]Z[h]^*$ of trace $\binom Nh$ as in [Q].

**Theorem.** For $1\le k<17$ put $f_k=\binom{17}k\binom{11+k}k/\binom{28}k$. Then
$$
 f_k\le M(34,2k)<\frac{403}{400} f_k .
$$
Equality on the left holds for $k\notin\{8,9\}$. For the remaining split, in each of its complementary formulations,
$$
 \frac{285532}{483}\le M(N,h)<\frac{28767349}{48300}.
$$
$$
\begin{array}{rr|r}
 N&h&\operatorname{Tr}R_h\\\hline
 34&16,18&2203961430\\
 38&16,22&22239974430\\
 40&18,22&113380261800
\end{array}
$$
This reduces the relative gap in [P] from 1 percent to 0.75 percent. The exact values in the table remain open here. See [F] for a different regime, the leading asymptotics.

By the reduction in [P] only $j=(8,9,11)$ needs a new upper bound. In fact the three rows correspond to choosing different positions for the conjugate signed complement in a volume product. Write $F$ for the maximum of $|[A_0 A_1 A_2]|^2$ for unit forms of degrees $2j_i$, where brackets extract the coefficient of a unit volume. For triples of sum 28 use
$$
 f(j)=\frac{\prod(28-j_i)!}{28!\prod j_i!},\qquad f=f(j)=285532/483 .
$$
The normalized powers of a common sum of 28 orthogonal coordinate pairs give $f$ by counting. Assume $F\ge b_*=(403/400)f$. A maximizing triple then cannot be simultaneously paired. Each slot is independently norming, and $\sum_i R_1(A_i)=I$ by orbital variation [A]. Put $U_i=R_2(A_i)$, $U=\sum_i U_i/3$.

Use [P, Leading eigenvalue] with the same $\sigma=.569273096$, individual amplitude bounds $\eta=(.595,.560,.504)$, six two-body caps $W$ and simultaneous squared overlap bound $P=.37$. These use only $F\ge f$ and nonpairing. In particular for **any** common orthonormal frame, if $P_k$ is the normalized pairing power at half-degree $k$,
$$
 \sum_i |\langle P_{j_i},A_i\rangle|^2\le P .\tag{1}
$$

# Four outside orbitals

Fix 26 active pairs. Split each input by outside particle number $w$ and active primitive degree $l$ relative to the active sum $\omega$ of the pairs. Let $Y_{iw}$ be the squared mass at $l=0$ (zero for odd $w$), and $V_{iw}$ the squared mass at all $l>0$. At even $w$ write $B_{iw}$ for the outside $w$-form multiplying the normalized active pairing power at half-degree $j_i-w/2$. Put
$$
 \beta_{iw}=\binom{26}{j_i-w/2}/\binom{28}{j_i},\quad
 A=\sum_i\sum_{w=0,4}\beta_{iw}Y_{iw},\quad
 D_i=\beta_{i2}Y_{i2},\quad D=\sum_i D_i .
$$
Here $D_i$ is a scalar local to this section. We will prove
$$
 \sum_i Y_{i2}+2.8(6A+2D)
 - .35\sum_i(V_{i0}+V_{i2})-.455\sum_i V_{i1}\le16.8P .\tag{2}
$$

## A constraint on the outside products

Choose a unit volume on the four outside orbitals. In an orthonormal basis of two-forms fixed by conjugate complementation, the volume coefficient of a wedge of two two-forms is their bilinear dot product. Such a basis exists since conjugate complementation is an antiunitary involution. Let $X$ have rows $X_i$ equal to the coordinates of $\sqrt{\beta_{i2}}B_{i2}$. For each real unit vector $r\in\mathbb R^6$, the form $\sqrt2\,r$ is a sum of two orthogonal coordinate pairs in some basis. Indeed its squared norm is two and the modulus of its exterior square is two. Its two nonnegative canonical coefficients therefore both equal one [Q].

Multiply that outside pairing by a common phase, leave the active pairing fixed and average (1) over the phase. The three outside counts $0,2,4$ have distinct frequencies. This gives
$$
 A+2\|Xr\|^2\le P .
$$
Stack the real and imaginary parts of $X$ as the rows of a real matrix $T$. Thus $TT^t\preceq (P-A)I/2$. For $h_i=e_i+\mathrm i e_{i+3}$ with indices starting at zero, the diagonal test of the positive difference at $h_i$ is $P-A-D_i$. Testing between $\overline h_i$ and $h_k$ gives, by Cauchy and arithmetic-geometric mean,
$$
 |X_i\cdot X_k|\le\sqrt{(P-A-D_i)(P-A-D_k)}
 \le P-A-(D_i+D_k)/2 .\tag{3}
$$
This uses positivity on the complexification of the real matrix. The identity term disappears because $h_i^t h_k=0$. In particular this bounds the **bilinear** outside product.

## Norming on the paired lines

For distinct positions $i,s,t$ let $w=0$ or $2$ at position $i$, and $u+v=4-w$ be the other outside counts. When the tested active part is paired, the other primitive degrees must coincide [I]. Indeed the active volume pairing pairs opposite weights on equal primitive strings. This follows by moving raising operators across the bracket until the shorter string ends. At equal degree $l$, multiplication by the divided power of order $26-l$ is an isometry from the bottom to the top of the string. This argument also covers odd $l$. Write their common degree as $l$ and put
$$
 a=j_i-w/2,\quad c=j_s-(u+l)/2,\quad e=j_t-(v+l)/2.
$$
For $l$ of parity $u$ between zero and $\min(2j_s-u,2j_t-v)$, the squared coupling coefficient divided by $f$ is
$$
 K_l^2=\frac{\binom{26-l}{a,c,e}^2}
 {f\binom{26}a\binom{26-l}c\binom{26-l}e} .\tag{4}
$$
Indeed the primitive lift at raising index $c$ multiplies a unit primitive by $\omega^c/(c!\sqrt{\binom{26-l}c})$. Collecting the divided powers gives the multinomial, and primitive complementation pairs the remaining primitive tensors isometrically. The outside trilinear volume norm is at most one since the counts are permutations of $(4,0,0),(2,2,0)$ or $(2,1,1)$. This also bounds the tensor contraction with a fixed unit outside test. Expand in matching active primitive bases and apply Cauchy to the outside norms.

The following inequalities are checked at all 398 combinations including permutations. The replay uses the successive squared ratios $ce/((26-l-c)(26-l-e))$ in steps of two.
$$
\begin{aligned}
 K_l&<.8,\\
 .8 K_0&<2.8\sqrt{\beta_{i2}\beta_{k2}} &&(w=2,\ l=0,\ k\text{ the other slot of count two}),\\
 .8 K_l&<.35 &&(w=2,\ l>0\text{ even}),\\
 .8 K_l&<.455 &&(w=2,\ l\text{ odd}).
\end{aligned}
$$

Testing the norming equation with the unit projection onto the specified paired line, including its outside factor, gives $\sqrt{Y_{iw}}\le .8$ for $w=0,2$. Indeed the other components match one-to-one under $(u,l)\mapsto(4-w-u,l)$, and $\sqrt{f/F}\le1$. A zero projection needs no test.

Now test with the unnormalized projection at $w=2$, so the left side after division by $\sqrt F$ is $Y_{i2}$. At $l=0$ the outside count zero contributes at most $.8$, and (3) bounds the other two factors after scaling. The two terms cost at most
$$
 2.8\sum_{k\ne i}\left(P-A-(D_i+D_k)/2\right).
$$
For $l>0$ use $\sqrt{Y_{i2}}\le.8$ and Cauchy over matching levels. The contribution for each ordered $(u,v)$ is bounded by $c_{uv}(V_{su}+V_{tv})/2$ with $c_{11}=.455$ and $c_{02}=c_{20}=.35$. Sum over $i$. Each unordered pair of positions occurs twice in the first sum and each remaining mass occurs twice with coefficient $c_{uv}/2$. This proves (2).

# Mean spectrum

Use the data **cov56.json.gz** in the order $[\mathcal T,\mathcal B,W,D',J',Y']$ of [P]. The tree $\mathcal T$ and caps $W$ are unchanged and checked again. Write
$$
 H=5.938,\quad x=1.04,\quad \tau=19/21,\quad
 G(y)=\frac{1/3+\tau y}{1/2-y+(3/2+3\tau)y^2}.
$$
As in [P] a unit eigenvector $g$ of $U$ at $y\ge x$ satisfies $R_1(g)\preceq G(y)I$. This uses the count 21 after two removals. Both $G$ and $yG$ decrease on this ray by expansion at $x$.

## Prefixes

Suppose the largest eigenvalue $y$ is at least $H$. Multiply the decreasing nonnegative canonical pair coefficients of its unit mode by $\sqrt y$ to obtain $w_i$. Their first $n$ entries sum to at most $n\sqrt{HG(H)}$, and the squared prefix sum is at most $\langle\omega_n,U\omega_n\rangle$ for the unnormalized sum of the first $n$ pairs [A].

Take $d=0,\ldots,6$ outside pairs, $n=28-d$. In slot $i$ at outside count $v$ and active primitive degree $l$ put $z=j_i-(v+l)/2$, $t=n-l-z$. The squared removal and creation factors for the normalized active pairing power of order $q$ are
$$
 L_q=\binom zq\binom{t+q}q/\binom nq,\qquad
 R_q=\binom tq\binom{z+q}q/\binom nq .
$$
This follows by applying the primitive lowering and raising factors $q$ times and dividing the squared result by $(q!)^2\binom nq$. The gain for the unnormalized sum is $nL_1=z(t+1)$.

Divide row $d$ of $\mathcal B$ by $10^9$. Its entries are three constants $a_i$, a slope $u$, three consecutive pairs $(Z_s,W_s')$, nine move multipliers and, only at $d=2$, a multiplier $e$ for (2). Take $e=0$ otherwise. All entries after the slope are nonnegative. The moves $(q,ac)$ use $01,02,10,12$ at $q=1$, then $01,02,10,12,21$ at $q=2$, where $ac$ moves $q$ pairs from $a$ to $c$. Use $r=f(j')/f$ for the resulting triple $j'$. This is valid even at permutations by [P, (1)].

Check the gain is at most $a_i+vu$ plus the following terms.

* On the paired line $l=0$, put $\beta=\binom nz/\binom{28}{j_i}$. Add $\beta\sum_s Z_s$ at $v=0,2d$, or $\beta Z_i$ at $v=2$ outside this set. Also add $\beta W_i'$ once at $v\in\{0,2,2d\}$. These are the overlap tests of [P].
* For each move add its multiplier times $\mathbf1_{i=a}L_q-\mathbf1_{i=c}r R_q$.
* At $d=2$ add $e$ times the coefficient of the sector mass on the left of (2).

Both calculations test all 1183 components, including the zero raising indices. Sum against the masses and divide by three. The moves contribute at most zero, so the squared prefix sum is bounded by
$$
 \frac{1}{3}\left(\sum_i a_i+2du+P\sum_s Z_s+
 \sum_s \eta_s^2 W_s'+16.8Pe\right).
$$
As in [A], round square roots upward at eight decimal places, use suffix minima, and take the concave majorant including zero. Its successive increments have squared sum below $H-.00034$, contradicting $y\ge H$ by summation by parts. The independent calculation uses ten decimal places and largest slopes.

## Spectral excess

Apply the mixed orbital inequality [A, (2)] to $s\ge2$ modes above $x$ with sum $T$, writing $E$ for the sum of their one-body matrices. Suppose $T\ge H+(s-1)x$. For $s\ge3$, use $G(x)<.318$ as before. For $s=2$ the first mode is at least $(H+x)/2$ when the selected modes are sorted, and $G((H+x)/2)<.073$. In $\operatorname{Tr} E^2$ the first square and both cross terms are therefore at most $2(.073)$ each, since each mode matrix has trace two. Thus (with $V=T+s/3$) we require
$$
 \frac{3T^2}{28}+\frac{3V^2}{56}
 \le T+s/9+s(T+V)/28+(C_s-s^2/28)/4,
$$
where $C_2=3(.073)+.318$ and $C_s=.318s^2$ otherwise. At $s=2$ the difference of left minus right has positive value $577301/126000000$ and positive derivative $2343/2000$ at $T=H+x$. For $s\ge3$ all six coefficients through degree two in $s-3,T-H-(s-1)x$ are positive. The replay tests every count using $(2s-1)G((H+(s-1)x)/s)+(s-1)^2G(x)$ for $C_s$. Both tests exclude the premise.

Taking all modes above $x$ and using the leading bound in the cases of zero or one gives $\sum(y_i-x)_+\le H-x$. Hence for $p=119/1134$,
$$
 \operatorname{Tr}[(U-pI)^2(U-xI)]\le(H-p)^2(H-x).
$$

# Terminal comparison and checks

Use exactly the terminal comparison of [P], including its row order, with $b_*,H,x$ above. In particular the lower bound $b_*$ enters the gap, removal Grams and joint Grams. Here the move factor is $f(j')/b_*$ at solved destinations, and remains one at the permutations $(1,10),(2,21),(3,20)$. The unchanged list of permitted destinations is justified by [P] using [A,B,L]. No transfer to $(8,10,10)$ or $(9,9,10)$ is made.

Scale the entries of $Y'$ outside the zero-based list $J'$ by $D'$. The first five multipliers are free and the rest are lower triangles in row order, with off-diagonal products counted twice. Both exact computations verify 855 entries, 228 positive definite blocks, 397 positive pivots and 114 zero coefficients including constants. The strictly positive multiplier on one makes the resulting identity impossible. Thus $F<b_*$.

Keep the certificate compressed and preceding modules in place. Use Python 3.10+ with assertions enabled. The first two commands check the proof. The last command uses NumPy.

~~~sh
python3 -B verifycov56.py
python3 -B replaycov56.py
python3 -B checkcov56.py
python3 -B checkoutside56.py
~~~

The controls test the six paired spectra, 855 paired trial rows and 37 move quantities on determinants, and reject 74 changes. The last script independently counts assignments in (4) and gives numerical diagnostics for (3) in 192 outside frames.

# References


[Q] [PC-90157](https://openrsi.foundation/openrsi-physics/commons/p/PC-090157/) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). R. Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6 and Lemma 5.7.

[F] R. Reuvers, [A quantitative de Finetti theorem for fermion pairs](https://arxiv.org/pdf/2612.22877v1), Section II.5, Theorem 8 for the leading asymptotics.


Zhang and Cui, earlier submissions [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431), [#8467](https://github.com/OpenRSI-Foundation/physics-commons/issues/8467), [#8477](https://github.com/OpenRSI-Foundation/physics-commons/issues/8477) and [#8488](https://github.com/OpenRSI-Foundation/physics-commons/issues/8488), including the references therein.

* [A] [Mean orbital comparison at (7,10,11)](https://github.com/DelicateNorman/pc-90157/blob/97b2fd1e2d4e12dfab81c75cbc6327116afc1efd/mean56.pdf).
* [B] [The triple (6,11,11)](https://github.com/DelicateNorman/pc-90157/blob/97b2fd1e2d4e12dfab81c75cbc6327116afc1efd/two56.pdf).
* [L] [All cuts through 32 fermions](https://github.com/DelicateNorman/pc-90157/blob/97b2fd1e2d4e12dfab81c75cbc6327116afc1efd/full32.pdf).
* [S] [Caps and shared cubic traces](https://github.com/DelicateNorman/pc-90157/blob/97b2fd1e2d4e12dfab81c75cbc6327116afc1efd/six231.pdf).
* [I] [Simultaneous overlap test](https://github.com/DelicateNorman/pc-90157/blob/97b2fd1e2d4e12dfab81c75cbc6327116afc1efd/inner30.pdf).
* [E] [Prefix bounds](https://github.com/DelicateNorman/pc-90157/blob/97b2fd1e2d4e12dfab81c75cbc6327116afc1efd/edges30.pdf).
* [P] [One-percent comparison at (8,9,11)](https://github.com/DelicateNorman/pc-90157/blob/97b2fd1e2d4e12dfab81c75cbc6327116afc1efd/percent56.pdf).
