---
title: "Two remaining Yang pairing inequalities in 28 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157 · a reduction, not unconditional sharpness"
---

# Result

Use ordinary exterior multiplication, increasing determinants orthonormal and inner products linear in the second entry. In $28$ complex orbitals, write
$$
 F_{ijk}=\max|[ABC]|^2,\qquad
 f_{ijk}=\frac{\binom{i+j}i\binom{14-j}i}{\binom{14}i},\qquad
 R_{ijk}=F_{ijk}/f_{ijk}
$$
over all unit forms of degrees $2i,2j,2k$ with $i+j+k=14$. Brackets take the coefficient of unit volume. The maximum equals the largest possible reduction eigenvalue for $2i$ particles out of $2(i+j)$ at trace $\binom{2(i+j)}{2i}$ in [Q], by signed conjugate complementation of the third slot. The entries may be permuted.

In a common orthonormal basis put $\omega=\sum_{s=1}^{14} e_{2s-1}e_{2s}$ and $P_i=\omega^i/(i!\sqrt{\binom{14}i})$. These give $R_{ijk}\ge1$ by counting. We abbreviate triples by their digits.

**Theorem.** For positive triples of sum fourteen,
$$
 \max_{i,j,k} R_{ijk}=\max\{R_{356},R_{455}\}.
$$
If this common maximum is greater than one, only 356 and 455 can attain it. In particular the two estimates
$$
 F_{356}\le168/13,\qquad F_{455}\le2268/143
$$
would prove all 28-orbital inequalities. Under those estimates, every maximizer for each of the seven triples below consists of simultaneous pairing powers up to phases and unitary changes of basis:
$$
 239,\quad248,\quad257,\quad266,\quad338,\quad347,\quad446 .
 \tag{1}
$$
We do not establish the two estimates here or assume paired competitors.

The triples containing a one are sharp by [R] and those starting with two twos by [E]. After sorting, the remaining possibilities are (1), 356 and 455. We show that **if a triple in (1) has largest ratio, every maximizer for that triple is paired**. This suffices, including when all ratios are one. The new case 347 uses up to three separate eigenbases on the same six blocks of weights. Their eigenvalue counts need not be the same.

# Setup and overlap estimates

We use the formulas of [H, Sharp Yang pairing for every even cut in 26 orbitals], with dimension changes detailed here. Fix a triple in (1) with largest ratio $R=F/f$, writing $F,f$ for its maximum and trial. In comparisons allow a zero entry with both maximum and trial one. Suppose a nonpaired maximizer exists. We may take equal slots identical by polarization at fixed third slot as in [H]. Indeed if the resulting diagonal maximum is paired, the fixed slot is paired, and the level factors below give simple top singular directions in the other slots.

Use actual degrees $a,b,c$ of the inputs $A,B,C$ in any order. Write $X_a=A$ etc., and $D$ for the sorted list of degrees with repetitions. Norming gives $\|AC\|^2=F$ and, with phases fixed for positive volume,
$$
 [WBC]=\sqrt F\langle A,W\rangle,\qquad
 \rho_A+\rho_B+\rho_C=I .
$$
For the last identity sum tests on orbital occupation. Here $\rho_A=R_1(A)$ with $R_r(A)=A_r A_r^*$ and $(A_r)_{I,J}=\langle e_I e_J,A\rangle$ on increasing splits of sizes $r,a-r$. Write $L_g$ for multiplication by $g$.

Divide **all** table entries after the triple label by 1000. The three $h$ and three $D_*$ values are in sorted degree order.
$$
\begin{array}{c|r|rrr|rrr}
 &\sigma&\multicolumn{3}{c|}{h}&\multicolumn{3}{c}{D_*}\\\hline
239&794&804&725&591&2572&3143&3572\\
248&769&808&665&573&2572&3448&3688\\
257&755&811&621&575&2572&3616&3733\\
266&750&812&591&591&2572&3710&3710\\
338&728&705&705&530&3143&3143&3665\\
347&679&698&624&509&3143&3423&3699\\
446&600&601&601&495&3409&3409&3660
\end{array}
$$
For each slot of half-degree $k$, any basis and any unit two-form $g$ we claim
$$
 |\langle P_k,X_{2k}\rangle|<h_k,\qquad \|g X_{2k}\|^2\le D_*(2k).
 \tag{2}
$$

Here is the simultaneous test of [H] in this dimension. In half-degree $i$ use the isometric copies of primitive $2l$-forms ($L_\omega^*p=0$) given by $\omega^{i-l}p/((i-l)!\sqrt{\binom{14-2l}{i-l}})$ for $0\le l\le\min(i,14-i)$. The commutator $[L_\omega^*,L_\omega]=14-\deg$ gives the orthogonal decomposition. With one paired slot, the bilinear volume in half-degrees $i,j$ divided by $\sqrt f$ pairs only equal levels by the unitary symmetric bracket $[pq\,\omega^{14-2l}/(14-2l)!]$ times
$$
 r_{ij,l}=\sqrt{\binom il\binom jl\bigg/\left(\binom{14-i}l\binom{14-j}l\right)} .
$$
These follow by substitution and the isometry to the top of the primitive string. The coefficients decrease on common levels since $i+j<14$.

Maximize the sum of real paired coefficients over bases of the fixed volume and phases of product one. Their imaginary parts are equal by phase variation. As in [H], the level-one components in the positive real eigenspace of the bracket sum to zero with weights $\sqrt{i(14-i)}$. Indeed this space is tangent to the $SU(28)$ orbit of $\omega$ by differentiating the constant top power and norm twice: the stabilizer has dimension $14^2+14\cdot15$, leaving $377$ dimensions, half the real primitive dimension. Differentiating the paired powers gives the stated relative weights.

Let $K_l$ have off-diagonal entries $r_{ij,l}$ on positions and zero diagonal. The weight vector has eigenvalue one for $K_1$, whose other eigenvalues have sum $-1$ and product $2\prod_i i/(14-i)$. They lie in $[-\sigma,0)$ by $\sigma^2-\sigma+2\prod_i i/(14-i)\ge0$. Also $\sigma I-K_2$ has positive leading principal minors.
 Thus the sum of real pairings on all positive levels is at most $\sigma/2$ times their total squared norm: use the tangent constraint and the lower spectral bound at level one, then $K_2$ on lists of norms at higher levels. Missing levels contribute zero.

Testing the three slots on paired powers and adding real parts, the mean $\mu$ of the real coefficients satisfies $3\sqrt R\,\mu\le3\mu^2+(3\sigma/2)(1-\mu^2)$, so $\mu\le\sigma/(2-\sigma)$ since $\mu=1$ was excluded. In any basis of the fixed volume, set one coefficient real $x$ by allowed phases and call the others $y,z$. With $r=r_{ij,1}$ for those other slots, testing the first gives $x\le r+(1-r)\operatorname{Re}(yz)$. If $x\ge h_k$, opposite phase changes produce a sum at least
$$
 h_k+2\sqrt{(h_k-r)/(1-r)}>3\sigma/(2-\sigma).
$$
Indeed $|y+\bar z|\ge2\sqrt{\operatorname{Re}(yz)}$. This contradiction proves the overlap bound (fixing volume does not affect absolute overlaps).

For creation in (2), if $d$ is the top squared norm, $d_0=(k+1)(14-k)/14$, we have
$$
 d\le d_0,\qquad 4(k+1)d(d-1)\le14 k(d_0-1+h_k^2).
 \tag{3}
$$
The first is [R]. For the second take a top eigenvector $g$ and use its paired coordinates [R] with nonnegative weights of sum $S$. Retaining it at the equal two-form gives $d S^2/14\le d_0-1+h_k^2$ by the first two squared raising factors.
 Weighted Cauchy–Schwarz in pair addition gives $d\le1+kS^2/(4(k+1))$ as in [H]: for weights and squared weights of occupied pairs summing to $J,Q$ counting singles as half, the input cost is at most $J(S-J)+1-Q$, and $J^2\le kQ$. This proves (3), which implies the table by rational comparison. We also use (3) at $14-k$ with the same $h_k$ for removal, by signed conjugate complementation.

# Linear certificate system

The following specifies the rows, using [H, (2)–(6)] with 28 in place of 26. Distinct input degrees label the forms, including when two slots are identical. Use a constant coordinate $e=1$ and, in each unordered block $p\le q$ of these degrees including self-pairs, nonnegative weights summing to one:
$$
 \max(0,p+q-28)\le j\le p,\qquad j\text{ even if }p=q .
$$
For either order $a,c$ of a block use the following coefficients there, zero elsewhere:
$$
\begin{aligned}
 T_i(a,c)=\operatorname{Tr}R_i(A)R_i(C):\quad&
 \sum_{l=0}^i(-1)^l\binom{a-j}l\binom{c-j}l\binom j{i-l},\\
 S_r(a,c)=\sum_{|I|=r}\|A L_{e_I}^* C\|^2:\quad&
 \binom{c-j}{c-r}\binom{a+c-j-r}{c-r}.
\end{aligned}
$$
Out-of-range binomials vanish. These are the squared two-copy string weights: the starting bidegree is $(j,p+q-j)$, explaining the cutoff. The commutator for moving indices is the second degree minus the first, independent of dimension. The alternating formula $S_r=\sum_i(-1)^i\binom{c-i}r T_i$ and inversion are unchanged. For identical inputs $T_p=1$ has coefficient $(-1)^j$. Mixed blocks use both parities.

Set $F=S_0(D_1,D_2)$ on the first two slots, and $\phi(a,b,c)=f_{a/2,b/2,c/2}$. The following rows vanish:

* **one** $a$: $\sum_{i\in D}T_1(a,i)-a e$, counting all positions;
* **f** $a,b$: $S_0(a,b)-F$ for two slots.

The following rows are nonnegative:

* **F**: $F-fe$;
* **tr** $a,b,r,i$: $\phi(a-r,b+r,c)S_{i-r}(b,i)-fT_r(a,i)$, $r$ even and $0<r\le\min(a,i)$.

Indeed norming $A$ and using largest ratio gives $F\|L_g^*A\|^2=\|gBC\|^2\le R\,\phi(a-r,b+r,c)\|gB\|^2$. Test on the $r$-split columns of $X_i$ and divide by $R$.

The next rows are positive semidefinite matrices.

* **M** $i$ is indexed by distinct degrees in increasing order satisfying $i\le\min(a,28-a)$. Use the recursion
$$
 M_i(a,c)=T_i(a,c)-\sum_{l<i}\frac{\binom{a-l}{i-l}\binom{c-l}{i-l}}{\binom{28-2l}{i-l}}M_l(a,c) .
$$
This is the Gram matrix of components in the kernel of common-index contraction. Its commutator with the adjoint in degree $l$ is $28-2l$, hence the divided lift to degree $i$ has squared norm factor $\binom{28-2l}{i-l}$. Contracting back gives exactly the recursion [H, (3)]. We use orders up to nine.

* **P** $b,r$ uses the remaining slots $a\le c$, retaining both even when equal, and $r=1,2,4,6$ as applicable.

For **P** let $n=(\binom ar,\binom cr)^t$, $d_0=\binom{28-b}r$, $v=(n^t,d_0)^t$ and
$$
 G=\begin{pmatrix} S_r(c,a)&x\\x&S_r(a,c)\end{pmatrix},
 \qquad x=\sum_{i=r}^a(-1)^i\binom ir T_i(a,c).
$$
Let $Z$ have upper block $(T_r(i,j))_{i,j=a,c}$ and
$$
 Z_{13}=S_{a-r}(b,a),\quad Z_{23}=S_{c-r}(b,c),\quad
 Z_{33}=\sum_{i=0}^{\min(b,r)}(-1)^i\binom{28-b-i}{r-i}S_{b-i}(b,b).
$$
The matrix row is
$$
 \delta\left(\frac{(G-Fnn^t/d_0)\oplus0}{f}+\tau\,vv^t/d_0\right)-Z,
\qquad
(\delta,\tau)=
\begin{cases}
(1,e)&r=1,\\
(D_*(b),e)&r=2,\\
(\phi(b,r,28-b-r),F/f)&r=4,6.
\end{cases}
$$
Indeed take the three maps on conjugated coefficients of $g$ given by $(L_g^* A)C,A(L_g^* C),L_g^*(AC)$, each divided by $\sqrt F$. Their Hilbert–Schmidt Gram has blocks $G/F,n,n^t,d_0$. The sign in $x$ comes from matching $i-r$ indices across the split, with $\binom ir$ choices for the removed indices, as in [H, (5)] and [A, (6)].
 After applying the adjoint of the third map, the images are the conjugated reductions of $A,C,AC/\sqrt F$ by slot norming. Their Gram is $Z$ by complementation and the alternating formula. The squared operator norm of the third map is the maximum of $\|gB\|^2$ on unit $g$. As in [H, (6)], it is at most $\delta$ for $r\le2$ and $R\delta$ otherwise. Applying that bound to each linear combination of the maps yields the row, using $G-Fnn^t/d_0\succeq0$ to increase $1/F$ to $1/f$ on the projected block in the first case.

# Separate spectral tests

The additional rows **atom** $b$ apply [H, (7)–(10)] with up to three spectator choices $b$ in one certificate. In each row use a **fresh** eigenbasis of $Y=(R_2(A)+R_2(C))/2$ for the remaining slots $a,c$. For each basis vector $g$ set
$$
 u=\langle g,Yg\rangle,\quad d=\|gB\|^2,\quad
 t=\operatorname{Tr}\rho_g(\rho_A+\rho_C)/2,\qquad m=(a+c)/2 .
$$
Here are the parameters, all decimals exact:
$$
\begin{array}{c|r|rrr}
 & b & L & K & U\\\hline
239&18&27/20&25.204287&2.215\\
338&16&14/11&28.95835&2.572\\
347&6&36/53&40.539199&3.421\\
347&8&22/25&37.223995&3.1355\\
347&14&56/47&32.13606&2.8575\\
446&12&27/25&35.056814&3.143
\end{array}
$$

Specifically $0\le u\le U$ by averaging removal caps at half-degrees $2,3,4,7$ respectively $1.858,2.572,3.143,3.699$ from (3) (degree seven here occurs in 347). Also $0\le d\le D_*(b)$ and
$$
 d\le m-(m-1)t,\quad d\le L-1+(2-L)t+Lu,\quad d\le t+K/(4u)\ (u>0),
$$
where
$$
 L=\frac{2}{f/\phi(a+2,b-2,c)+f/\phi(a,b-2,c+2)},\qquad
 K=\tfrac12\sum_{i=a/2,c/2}\big(i(15-i)-14(1-h_i^2)\big)
$$
counting both slots.

For clarity $d=2t-1+z$ with $z=\|L_g^*B\|^2$ by the split formula. In adapted paired coordinates removal has at most $m+1$ eligible terms per output, so $z\le(m+1)(1-t)$ by Cauchy–Schwarz and joint versus individual occupations. Transferring two indices from $B$ to either other slot, dividing by the respective trial ratios and adding, gives $z\le L(1-t+u)$. Finally $uS^2\le K$ by testing $Y$ at the equal two-form and retaining the eigenvector $g$; the squared lowering factors at level $l$ are $(i-l)(15-i-l)/14$. Weighted Cauchy–Schwarz gives $z\le S^2/4+1-t$ since removing a whole pair of weight $r_i$ from a determinant of whole-pair weight $W$ costs at most $r_i(S-W+r_i)$ times its probability. This proves the stated bounds and gives
$$
 d\le1+\frac{(m-1)L}{m+1-L}u,\qquad
 d\le1+\frac{(m-1)K}{4mu}\quad (u>0).
 \tag{4}
$$

At $r=2$ use $G,d_0$ from the joint matrices and $\nu=(\binom a2+\binom c2)/2$. The inner product of the last output with the average of the first two at each $g$ equals $u$ and the last squared norm is $d$. Thus $d=0$ forces $u=0$ (take $0/0=0$). By Cauchy–Schwarz and then projection as in [H, (9)],
$$
 \sum_g u^2/d\le\frac{\sum_{i,j}G_{ij}}{4F}
 \le\frac{\sum_{i,j}G_{ij}}{4f}-(F/f-e)\nu^2/d_0=:B_0.
$$

The certificate identifiers consist of the triple and a digit $j_*$, zero if no spectral test is used. Use digit 1 if at most one $u$ is at least $6/5$, digit 2 otherwise, **in the test with largest spectator degree**. This means $b=18,16,14,12$ in 239, 338, 347, 446 respectively. In 3471 we use two additional tests with $b=6,8$ and impose no count on either.

After the identifier and $b$, divide the eight integers below by $10^8$. In order they give $p,q,v,z',g',h',w,i'$ such that
$$
 u^2/d\ge p+qu+vd+z't+g'u^2+h'ud+wut+i'{\bf1}_{u\ge6/5}.
 \tag{5}
$$

~~~
2391 18  -2169 38886870 -3749033 0 27983337 -6208375 0 -18519938
2392 18  -1006 37764692 -3555442 0 18213882 -3712759 0 7782045
3381 16  -4072 37219531 -3416861 0 29842247 -6412297 0 -31616869
3382 16  -1232 37065695 -3423255 0 18058046 -3611669 0 9324175
3471 6  -948322 47839359 -701887 -1508736 48667783 -35879847 10696112 0
3471 8  -514636 49903321 -2797089 -987204 46613072 -31675048 8375824 0
3471 14  -7630 41006051 -4127777 0 29731936 -7095042 0 -39974721
3472 14  -2224 39794925 -3939657 0 17872184 -3855797 0 9580540
4461 12  -9342 38980184 -3718015 0 31184491 -7101370 0 -55980032
4462 12  -3611 39974436 -3967316 0 18790804 -4100255 0 11152973
~~~

Here is the interval check for (5). When $w\ne0$ and $z'+wu\le0$ substitute $t\ge(d+1-L-Lu)/(2-L)$, using its lower endpoint. For positive coefficient use $t\le(1+d)/2$ at $d\le1$, $t\le(m-d)/(m-1)$ at $d\ge1$. Thus in all cases the right side is bounded above by $B(u)-A(u)d$. At $d=u=0$ check $B(0)<0$. Split $[0,U]$ at $6/5$ and also at $-z'/w$ when present, using each formula out to both closed endpoints.

Write $G_0(d)=u^2+Ad^2-Bd$. Check $G_0(l)\ge0$ at the lower endpoint $l=0$ or 1, and one of:

* $A\ge0$ and either $2Al-B\ge0$ or $4Au^2-B^2\ge0$;
* for some upper bound $D'$ in (4), $D_*(b)$, or 1 in the branch $d\le1$, $G_0(D')\ge0$ and either $A\le0$ or $2AD'-B\le0$.

This suffices by minimizing the quadratic. Clear the reciprocal bound with $u^2$ for the value and $u$ for the derivative; $u=0$, $d>0$ follows by continuity with $d\le1$. All polynomial tests have degree at most four. To certify nonnegativity on $[s,t_0]$, check nonnegative coefficients in $(1+x)^4 P((s+t_0 x)/(1+x))$. If the tests do not yet certify an entire interval, bisect and check both halves. This gives respectively $29,30,27,31,22,20,30,26,23,28$ terminal intervals in the order shown, with depth at most 16.

The nonnegative row **atom** $b$ is $B_0$ minus the dot product of the indicated row of coefficients with
$$
 \left(378e,\nu e,d_0e,\frac{27(a+c)}2 e,\frac14\sum_{i,j=a,c}T_2(i,j),
 \frac12\sum_{i=a,c} S_{i-2}(b,i),\frac14\sum_{i=a,c}(i-1)(ie-T_1(i,b)), j_* e\right).
$$
The first seven entries sum the monomials as in [H]. For $ud$ pair $Y$ with the two-body reduction of the complemented spectator, and for $ut$ count $i-1$ partners per occupied orbital against $I-\rho_B$. The count terms use the signs in (5); both extra directions in 3471 have $i'=0$.

# Integer separation

For each identifier take the list in **reduction28.json**. Every term specifies a row name, its arguments as above and finally a multiplier. The scalar multipliers are nonnegative integers except for **one** and **f**, which multiply zero. The matrix multipliers are symmetric, given by the upper triangle in row order. Pair by the trace of the product (twice the off-diagonal terms). All these multipliers are positive definite by their leading principal minors, checked by determinant expansion.

Add the terms. This functional must be nonnegative. Compute its coefficients by evaluating on the separate coordinate vectors, including the constant vector ($e=1$, weights zero); set $e=0$ on the other vectors. With $c_0$ the constant coefficient and $c_{pqj}$ the weight coefficients, the table lists the number of weights and the floor of
$$
 -c_0-\sum_{p\le q}\max_j c_{pqj}.
$$
$$
\begin{array}{c|r|r}
2391&30&2219254798887\\
2392&30&60058464911049\\
2480&34&6060325378721\\
2570&38&17288275850228\\
2660&15&51655089972712\\
3381&18&31942415804900\\
3382&18&57140163572908\\
3471&40&267913268241\\
3472&40&6489430897137\\
4461&21&6580988964786\\
4462&21&21264427204197
\end{array}
$$
Thus the functional is strictly negative, since the weights in every block are nonnegative of sum one. This gives the contradiction and proves the reduction.

The exact checks in verify28.py and scalar28.py use the standard library. The supplementary replay28.py uses triangular inversion, lifted complement reductions and real-root isolation. The determinant and paired diagnostics in check28.py are separate. No floating-point optimization enters the proof.

# Sources

* [Q] [PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5 and Lemma 5.7.
* Zhang and Cui, [preceding version](https://github.com/DelicateNorman/pc-90157/tree/6e57e4af98cb634e0f55b63e64b11dd45767de05) of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431). [E] [Two four-forms](https://github.com/DelicateNorman/pc-90157/blob/6e57e4af98cb634e0f55b63e64b11dd45767de05/extension.pdf); [A] [Sharp 24-orbital result](https://github.com/DelicateNorman/pc-90157/blob/6e57e4af98cb634e0f55b63e64b11dd45767de05/sharp24.pdf); [H] [Sharp 26-orbital result](https://github.com/DelicateNorman/pc-90157/blob/6e57e4af98cb634e0f55b63e64b11dd45767de05/sharp26.pdf).
