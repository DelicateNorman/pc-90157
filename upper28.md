---
title: "Seven sharp Yang pairing values and two bounds in 28 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · unconditional finite-dimensional results"
---

# Theorem

In 28 orbitals put
$$
 F_{ijk}=\max |[ABC]|^2,\quad
 f_{ijk}=\binom{i+j}i\binom{14-j}i/\binom{14}i,\quad
 R_{ijk}=F_{ijk}/f_{ijk}
$$
for positive integers of sum fourteen, abbreviated by their digits. Take arbitrary unit complex forms of degrees $2i,2j,2k$, ordinary exterior multiplication, increasing determinants orthonormal, inner product linear in the second entry and brackets for the coefficient of unit volume.

**Theorem.** We have the following unconditional equalities:
$$
\begin{array}{c|ccccccc}
 ijk&239&248&257&266&338&347&446\\\hline
 F_{ijk}&550/91&675/91&108/13&112/13&825/91&150/13&2100/143.
\end{array}
$$
Equality holds precisely for simultaneous paired powers up to a common unitary and individual phases. We also prove
$$
 1\le R_{356}<511/500,\qquad 1\le R_{455}<107/100,
 \quad f_{356}=168/13,\quad f_{455}=2268/143 .
 \tag{1}
$$
These two upper bounds do **not** assert sharpness.

The trial comes from counting partitions for $P_i=\omega^i/(i!\sqrt{\binom{14}i})$ with $\omega=\sum_{s=1}^{14}e_{2s-1}e_{2s}$ in a common basis. Signed conjugate complementation in the third slot identifies the maximum with the sharp largest eigenvalue in [Q] at trace $\binom{2(i+j)}{2i}$. All permutations are allowed. In particular, together with Yang's theorem [R] and the two-four-form result [E], the exact values cover every 28-orbital cut with a four-form slot, including four retained particles.

# Order of proof

The previous reduction [D] proves
$$
 \max_{i+j+k=14} R_{ijk}=\max(R_{356},R_{455}).
$$
Its equality results for the other seven triples were conditional on both right-hand ratios being one. Here we first bound the right side, then use absolute upper estimates instead of the largest-ratio assumption. Each line of the following table is a contradiction test at the listed threshold $H$. Write $F,f,R$ without subscripts for the triple being tested.

$$
\begin{array}{c|cccccccccccc}
 &A&B&C&D&E&F&G&H&I&J&K&L\\\hline
 ijk&455&356&356&248&257&266&338&446&239&347&356&347\\
 1000H&1070&1070&1040&1000&1000&1000&1000&1000&1000&1010&1022&1000
\end{array}
$$

* In stages A and B assume $R$ is largest among all triples and $R\ge H$. Ruling out both cases bounds **all** ratios strictly below $107/100$ by [D].
* In each subsequent stage assume only that $R\ge H$ and there is a nonpaired maximizer. When $H>1$ nonpairing is automatic. Thus a contradiction gives $R<H$ if $H>1$, and gives $R=1$ together with the equality classification if $H=1$.

The comparisons use an upper ratio $U(s)$ on each sorted triple $s$. In stages C through L use one for entries zero or one and for two twos, including the trivial convention of trial and maximum one for a zero entry. Otherwise start at $107/100$ and take the minimum with the thresholds of **earlier, completed stages from C onward** for $s$. Only after both cases of a split test do we update. For example J uses the bound $1.04$ from C for 356; K can use $1.01$ for 347; L uses $1.022$ for 356. No bound from L is needed for K.

Suppose there is a maximizing triple as in the relevant test. With repeated degrees we take the two slots identical: polarization at fixed third slot gives a diagonal maximum by $4XY=(X+Y)^2-(X-Y)^2$ and the parallelogram law. If that maximum is paired then with the third slot paired there is a simple top direction in the two equal slots by the paired levels in [D]; the original triple is paired as well.

# Overlaps and operator norms

Index the inputs $A,B,C$ by their **actual** degrees $a,b,c$ as in [D], with $X_b=B$ etc. We use these letters for forms independently of stage labels. For positive volume $\sqrt F$, each slot functional equals $\sqrt F$ times the inner product against its input. Consequently $\|AC\|^2=F$ and $\rho_A+\rho_B+\rho_C=I$ by counting each occupied orbital once. Write $R_r(B)=B_r B_r^*$ with $(B_r)_{I,J}=\langle e_I e_J,B\rangle$ for the split into $r,b-r$ indices, and $\rho_B=R_1(B)$.

Use the table in [D, (2)] for the seven triples and append the following rows, all entries after the triple divided by 1000:
$$
\begin{array}{c|r|rrr|rrr}
 &\sigma&\multicolumn{3}{c|}{h}&\multicolumn{3}{c}{D_*}\\\hline
356&651&696&561&521&3143&3583&3673\\
455&556&591&525&525&3404&3486&3486
\end{array}
$$
The overlap estimate in [D] needs **only** the nonpaired maximizing triple for the current cut and $R\ge1$. Indeed the first-level three-position matrix has eigenvalue one on the tangent weights and remaining eigenvalues in $[-\sigma,0)$, checked by $\sigma^2-\sigma+2\prod_i i/(14-i)\ge0$. The second-level matrix is bounded above by $\sigma I$ by leading minors. The factors on common levels are
$$
 r_{ij,l}^2=\binom il\binom jl\bigg/\left(\binom{14-i}l\binom{14-j}l\right).
$$
Thus the maximum mean real paired coefficient over common special unitary changes and phases of product one is at most $\sigma/(2-\sigma)$. As in [D], the strict inequality $h_k+2\sqrt{(h_k-r)/(1-r)}>3\sigma/(2-\sigma)$ for $r=r_{ij,1}$ in the other slots excludes absolute paired overlap $\ge h_k$ in slot $k$. This uses the sorted positions, not a comparison with another maximum.

## Stronger overlap for the repeated input of 455

Write $X$ for the repeated ten-form, $Y$ for the eight-form, and $P$ for the largest squared paired overlap of $X$. We show $P<P_0=113/1000$. Suppose otherwise, choosing a nearest basis and phases with $\langle P_5,X\rangle=\sqrt P$ and positive volume. If $P=1$, the fixed paired slot already forces pairing. Otherwise let $w$ be the fraction of $1-P$ at level one. Its primitive two-form has negative bracket with itself, equal to minus its squared norm, by nearest-point orthogonality [T, A stronger diagonal exclusion]. This follows in dimension 28 from the tangent calculation in [D].

Put $q=\langle P_4,Y\rangle$, $x=\sqrt R\operatorname{Re}q$. Test the $Y$ and $X$ functionals on their paired powers. Since $r_{55,1}=5/9$, $r_{55,2}=5/18$, $r_{54,1}^2=2/9$, $r_{54,2}^2=1/27$, with further factors smaller, we get
$$
 x\le B=P+(1-P)b,\quad b=5(1-w)/18-5w/9,\qquad
 P|\sqrt R-q|^2\le v(1-P)(1-|q|^2),\quad v=(1-w)/27+2w/9 .
$$
The latter is Cauchy–Schwarz with weights on $X$. Thus $x^2<R$ since an endpoint would force $q=\sqrt R$ and $x\ge1>B$. As $B\ge P_0-5(1-P_0)/9>-1/2$,
$$
 v(1-P)\ge P\frac{(R-x)^2}{R-x^2}
 \ge P\frac{(R-B)^2}{R-B^2}\ge P\frac{1-B}{1+B}.
$$
The fraction decreases in $x<1$ in its domain and increases in $R\ge1$ at $B$. This gives $P(1-b)(1-v)\le v(1+b)$, impossible since at $P_0$ left minus right has constant $7597/243000$ and discriminant $-1575911/9447840000$ as a quadratic in $w$.

## Creation

For any slot $B$ of half-degree $k$, $\|g B\|^2\le D_*(b)$ on unit two-forms $g$. Use [D, (3)] for the top squared norm $d$, namely
$$
 d\le d_0=(k+1)(14-k)/14,\qquad
 4(k+1)d(d-1)\le14k(d_0-1+P_*).
$$
Take $P_*=h_k^2$ except $P_*=113/1000$ for the repeated slot of 455. The first bound uses [R]. The second combines the test with the equal two-form in adapted coordinates of the top direction with weighted Cauchy–Schwarz in pair addition, independent of other cuts. Use the same bounds at $14-k$ with the same $P_*$ for removal by complementing.

# Rows with absolute bounds

Use the coordinate convention of [D, Linear certificate system]. We restate it for reproduction. Use a constant $e=1$. Each unordered pair $p\le q$ of input degrees (including self-pairs, no duplicate blocks) has weights of sum one, nonnegative with indices
$$
 \max(0,p+q-28)\le j\le p,\qquad j\ \text{even for }p=q.
$$
For either order $a,c$ of a block the following expressions have coefficients as displayed there, zero elsewhere:
$$
\begin{aligned}
 T_i(a,c)=\operatorname{Tr}R_i(A)R_i(C):\quad&
 \sum_{l=0}^i(-1)^l\binom{a-j}l\binom{c-j}l\binom j{i-l},\\
 S_r(a,c)=\sum_{|I|=r}\|A L_{e_I}^* C\|^2:\quad&
 \binom{c-j}{c-r}\binom{a+c-j-r}{c-r}.
\end{aligned}
$$
Use zero outside binomial ranges. These independent blocks describe the squared norms of the two-copy components [D, T]; identical inputs remove the odd indices. No ratio assumption enters. Use $D$ for the sorted degree list with repetitions, $F=S_0(D_1,D_2)$ using its first two entries, $F_*=Hf$, and $\phi(a,b,c)=f_{a/2,b/2,c/2}$. When applied to actual degrees let $U(a,b,c)$ denote the upper ratio above on the corresponding half-degrees.

For a proposed transfer destination $(p,q,s)$ of actual degrees summing to 28 define
$$
 W(p,q,s)=\phi(p,q,s)
 \begin{cases}
 1 & \text{in A or B, or if the destination is a permutation of } D,\\
 U(p,q,s)/H&\text{otherwise}.
 \end{cases}
$$
Thus the maximum at the destination is at most $R W$. In A and B this follows from the largest ratio, for a permutation it is equality, and in the last case use $R\ge H$. This definition does **not** use a yet-unproved upper bound $H$ on the tested triple.

* The vanishing rows **one** $a$ and **f** $a,b$ are $\sum_{i\in D} T_1(a,i)-a e$ and $S_0(a,b)-F$ for two slots, respectively.
* **F** is $F-F_*e\ge0$. **diag** $a$ occurs only in A and is $\phi(a,a,28-2a) F/f-S_0(a,a)\ge0$ by largest ratio.
* **tr** $a,b,r,i$ is
$$
 W(a-r,b+r,c)\,S_{i-r}(b,i)-fT_r(a,i)\ge0 .
$$
Indeed for even $0<r\le\min(a,i)$ and an $r$-form $g$, slot norming gives $F\|L_g^* A\|^2=\|gBC\|^2\le R W(a-r,b+r,c)\|gB\|^2$. Test on all $r$-split columns of $X_i$ and divide by $R$.

## Matrix rows

**M** $i$ is unchanged, indexed by distinct degrees $a$ in increasing order with $i\le\min(a,28-a)$:
$$
 M_i(a,c)=T_i(a,c)-\sum_{l<i}
 \frac{\binom{a-l}{i-l}\binom{c-l}{i-l}}{\binom{28-2l}{i-l}}M_l(a,c).
$$
This is positive semidefinite by the common-index lift of [T, (3)], as in [D]. It applies through order ten here: the commutator in degree $l$ is $28-2l$ and the divided lift to degree $i$ has squared norm factor $\binom{28-2l}{i-l}$. The index condition keeps the lift on its string.

For **P** $b,r$ take remaining slots $a\le c$, retaining both even if equal. Here $r=1,2,4,6,8$ with $r\le a$. Put $n=(\binom ar,\binom cr)^t$, $d_0=\binom{28-b}r$, $V=(n^t,d_0)^t$,
$$
 G=\begin{pmatrix}S_r(c,a)&x\\x&S_r(a,c)\end{pmatrix},\qquad
 x=\sum_{i=r}^a(-1)^i\binom ir T_i(a,c),\qquad J=G-Fnn^t/d_0 .
$$
Use symmetric $Z$ with upper block $(T_r(i,j))_{i,j=a,c}$ and last column
$$
 S_{a-r}(b,a),\quad S_{c-r}(b,c),\quad
 \sum_{i=0}^{\min(b,r)}(-1)^i\binom{28-b-i}{r-i}S_{b-i}(b,b).
$$
Then the matrix row is
$$
 \delta\left(\frac{J\oplus 0}{h}+\tau\frac{VV^t}{d_0}\right)-Z ,
$$
with the following parameters.

$$
\begin{array}{c|ccc}
 &\delta&h&\tau\\\hline
 r=1 &1&F_*&e\\
 r=2 &D_*(b)&F_*&e\\
 r\ge4,\text{ A or B} &\phi(b,r,28-b-r)&f&F/f\\
 r\ge4,\text{ C through L} &\phi(b,r,28-b-r)U(b,r,28-b-r)&F_*&e
\end{array}
$$

For positivity take the three maps on conjugated $r$-form inputs given by $(L_g^* A)C,A(L_g^* C),L_g^*(AC)$, all divided by $\sqrt F$. As in [D, T], their Hilbert–Schmidt Gram is $(J\oplus0)/F+VV^t/d_0$ with $J\succeq0$ by projection. This holds at $r=8$ too: the determinant expansion in [A, (6)] for the cross entry has sign $(-1)^i$ when $i-r$ indices cross and counts $\binom ir$ choices for the removed indices. Applying the adjoint of the third map gives the conjugated reductions of $A,C,AC/\sqrt F$ by norming, with Gram $Z$ by complementation. The squared operator norm of the third map is the maximum of $\|gB\|^2$ over unit $g$. It is bounded by $\delta$ except in the third table row, where we have $\delta F/f$. In the latter case multiply the Gram by this bound directly. In all other cases use $\delta$ and then replace $J/F$ by $J/F_*$. This proves positivity.

# Spectral rows

Use **atom** $b$ as in [D, Separate spectral tests], with the following changes. The eigenbasis is taken anew for each $b$. For remaining slots $a,c$, let $g$ run through an orthonormal eigenbasis of $Y=(R_2(A)+R_2(C))/2$, and put
$$
 u=\langle g,Yg\rangle,\quad d=\|gB\|^2,\quad
 t=\operatorname{Tr}\rho_g(\rho_A+\rho_C)/2,\qquad m=(a+c)/2 .
$$

The numerical inputs are
$$
\begin{array}{c|r|rrr}
\text{stage}& b& L & K & u_{\max}\\\hline
G&16&749/550&28.95835&2.572\\
H&12&2889/2500&35.056814&3.143\\
I&18&27/20&25.204287&2.215\\
J&14&20800/17271&32.13606&2.8575\\
K&6&3600/5621&42.103134&3.6085\\
L&6&36/53&40.539199&3.421\\
L&8&22/25&37.223995&3.1355\\
L&14&14308/11871&32.13606&2.8575
\end{array}
$$
In detail
$$
 L=\frac{2}{f/W(a+2,b-2,c)+f/W(a,b-2,c+2)},\qquad
 K=\frac12\sum_{i=a/2,c/2}\big(i(15-i)-14(1-h_i^2)\big).
$$
Count both slots. For $u_{\max}$ average the removal bounds at half-degrees $2,3,4,5,6,7$ of $1.858,2.572,3.143,3.557,3.660,3.699$, respectively, wherever used, by (3) for the complemented inputs.

With $0\le u\le u_{\max}$ and $0\le d\le D_*(b)$,
$$
 d\le m-(m-1)t,\quad d\le L-1+(2-L)t+Lu,\quad d\le t+K/(4u)\quad(u>0\text{ for the last}).
$$
For the middle inequality transfer two indices from $B$ into each of $A,C$, divide by the respective $W/f$, and add. The split identity gives $d=2t-1+\|L_g^*B\|^2$ and mean squared creation $1-t+u$ on $A,C$. The first and third estimates are unchanged from [D]. The first uses at most $m+1$ eligible removed pairs. For the third the top direction retained in the test of $Y$ at the equal two-form gives $u S^2\le K$ where $S$ is the sum of the paired weights of $g$; weighted Cauchy–Schwarz gives $\|L_g^*B\|^2\le S^2/4+1-t$. Thus
$$
 d\le 1+\frac{(m-1)L}{m+1-L}u,\qquad
 d\le1+\frac{(m-1)K}{4mu}\quad(u>0).
$$

For $G,d_0$ at $r=2$ and $\nu=(\binom a2+\binom c2)/2$, use
$$
 \sum_g u^2/d\le \frac{\sum_{i,j}G_{ij}}{4F_*}
       -(F/F_*-e)\nu^2/d_0=:B_0.
$$
Indeed the inner product of the third output with the mean of the other two is $u$ and the third squared norm is $d$, so $d=0$ gives $u=0$ (set $0/0=0$). Cauchy–Schwarz gives the bound with $F$ replacing $F_*$; the projection inequality $J\succeq0$ then permits this decrease of the denominator.

## Directional estimates

Each identifier has the stage letter and a suffix $j$. Zero means no count split. Otherwise use 1 if at most one eigenvalue $u$ is at least the cutoff, and 2 otherwise. The cutoff is $6/5$ except in stage L where it is $11/10$. In L only the basis with $b=14$ enters the count.

After identifier and $b$ divide by $10^8$ to get $(p,q,v,z',g',h',w,i')$ for the lower estimate, writing $\xi$ for the cutoff:
$$
 u^2/d\ \ge\ p+qu+vd+z't+g'u^2+h'ud+wut+i'{\bf1}_{u\ge\xi}.
 \tag{4}
$$

~~~
G1 16  -3454 37204037 -3421517 0 27653241 -5884677 0 -24767507
G2 16  -1529 37570125 -3515953 0 16972141 -3437729 0 7979138
H1 12  -10928 38942492 -3701865 0 31267711 -7161252 0 -55982036
H2 12  -3865 39946370 -3961375 0 18161335 -3959038 0 9760270
I0 18  -715 38674172 -3725973 0 20854061 -4409996 0 0
J1 14  -8077 41064317 -4140145 0 29470389 -7039156 0 -38907835
J2 14  -2293 39856645 -3951933 0 17720536 -3827784 0 9367140
K0 6  864473 24577346 -119028 -3528563 51951777 -40571669 37829821 0
L1 6  -777567 46541679 -786689 -1615084 48435360 -35445133 11743227 0
L1 8  -487350 49799540 -2869345 -988092 46301444 -31311111 8425129 0
L1 14  -12431 40904462 -4094663 12099 29426934 -6886756 -237563 -39498620
L2 14  -6004 40133100 -3997539 7950 17898542 -3832976 -144443 7888406
~~~

We give exact sign instructions since the sign of $w$ now varies. Split $[0,u_{\max}]$ at $\xi$ and, if $w\ne0$, at $-z'/w$ (strictly between 0 and $\xi$). Keep each formula out to both closed endpoints. When $z'+wu$ is negative substitute $t\ge(d+1-L-Lu)/(2-L)$ using its lower endpoint. For positive sign use $t\le(1+d)/2$ at $d\le1$, $t\le(m-d)/(m-1)$ at $d\ge1$. These substitutions increase the right side to $B(u)-A(u)d$. At $u=d=0$ check $B(0)<0$ on the applicable branch.

For $d>0$ set $G_0(d)=u^2+Ad^2-Bd$. Test $G_0(l)\ge0$ at the lower endpoint $l=0$ or 1, and at least one of:

* $A\ge0$ and either $2Al-B\ge0$ or $4Au^2-B^2\ge0$;
* for some upper bound $D'$ on $d$, $G_0(D')\ge0$ and either $A\le0$ or $2AD'-B\le0$.

Use $D_*(b)$, the two upper bounds in $u$ above, and 1 on the restricted branch $d\le1$. These tests suffice by minimizing a quadratic. Clear the reciprocal bound by $u^2$ for values and $u$ for derivatives; $u=0,d>0$ follows by continuity with $d\le1$. To certify a polynomial $P$ nonnegative on $[s,t_0]$ check nonnegative coefficients of $(1+x)^4 P((s+t_0x)/(1+x))$; degree is at most four. If not yet certified, bisect and repeat on both halves as in [D]. This terminates with
$$
 28,28,22,23,37,24,26,22,24,24,35,31
$$
terminal intervals respectively, at depth at most 16.

The nonnegative row **atom** $b$ is $B_0$ minus the dot product of the row in (4) with
$$
 \left(378e,\nu e,d_0 e,\frac{27(a+c)}2 e,\frac14\sum_{i,k=a,c}T_2(i,k),
 \frac12\sum_{i=a,c} S_{i-2}(b,i),\frac14\sum_{i=a,c}(i-1)(ie-T_1(i,b)), j e\right).
$$
As in [D], these sum the monomials over the eigenbasis, counting repeated slots twice. For $ud$ pair $Y$ with the reduction of the complemented spectator; for $ut$ count partners against $I-\rho_B$. The last term after multiplication is a lower bound by sign and count.

# Sixteen separations

Use the accompanying upper28.json. Each list item gives the row name, arguments in the order specified above, and multiplier. The multipliers are nonnegative integers except for the two equality types (unrestricted integers) and matrix types (positive definite integer matrices, upper triangle in row order reflected across the diagonal). Check positive leading principal minors by determinant expansion. Use the trace of the product for matrix terms, counting off-diagonals twice.

Add all terms of each list. This functional must be nonnegative. Obtain its coefficients by evaluating it on the separate coordinate vectors, including $e=1$ alone for its constant coefficient $c_0$ and $e=0$ when computing the other coefficients $c_{pqj}$. The following table gives the number of weights and the floor of
$$
 -c_0-\sum_{p\le q}\max_j c_{pqj}
$$
over the blocks of the tested triple.
$$
\begin{array}{c|r|r@{\qquad}c|r|r}
 A0&20&925913554719&H1&21&5819023684242\\
 B0&42&12341447735240&H2&21&3293552820682\\
 C0&42&857428248738&I0&30&1220216146635\\
 D0&34&1475839015199&J1&40&2252097685776\\
 E0&38&6873189906191&J2&40&9263191340220\\
 F0&15&23736287200863&K0&42&1349386368146\\
 G1&18&23083937609435&L1&40&36549000341\\
 G2&18&10873200887595&L2&40&2804129922819
\end{array}
$$
The positive floors force a negative value since the weights in each block sum to one. This proves the contradictions in the stated order and completes the theorem.

The certificate is checked by verifyupper28.py with the included scalar28.py and the standard library. The auxiliary SymPy program replayupper28.py rebuilds the stage bounds after each completed stage, uses inverted traces and lifted complements, compares all 517 coordinates and tests (4) by isolating real roots. The determinant and paired checks in checkupper28.py are additional diagnostics. No numerical search enters the proof.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/52e78d2d2558c5599bae0f42da84f32cc97b0131) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [D] [Reduction to two triples](https://github.com/DelicateNorman/pc-90157/blob/52e78d2d2558c5599bae0f42da84f32cc97b0131/reduction28.pdf); [A] [Sharp 24-orbital result](https://github.com/DelicateNorman/pc-90157/blob/52e78d2d2558c5599bae0f42da84f32cc97b0131/sharp24.pdf); [T] [Sharp 26-orbital result](https://github.com/DelicateNorman/pc-90157/blob/52e78d2d2558c5599bae0f42da84f32cc97b0131/sharp26.pdf); [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/52e78d2d2558c5599bae0f42da84f32cc97b0131/extension.pdf).
