---
title: "All even cuts of thirty fermions in 104 to 1000 orbitals"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Result

Take a unit thirty-form $\Psi$ on $\mathbb C^{2m}$. Use ordinary exterior multiplication, orthonormal increasing determinants, and an inner product linear in its second argument. Write $R_h(V)=V[h]V[h]^*$ with $V[h]_{I,J}=\langle e_I e_J,V\rangle$ for $|I|=h$, $|I|+|J|=\deg V$.

**Theorem.** Let $1\le r<15$ and $52\le m\le500$. Then
$$
 \max_\Psi\lambda_{\max}(R_{2r}(\Psi))=
 \binom{15}r\binom{m-15+r}r\bigg/\binom mr .
$$
The trace is $\binom{30}{2r}$ as in [Q]. The maximizers are precisely the unitary and phase orbit of
$$
 P_{15},\qquad P_q=\frac{\omega^q}{q!\sqrt{\binom mq}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i}.
$$
There is no restriction to paired competitors.

The result for $52\le m\le120$ is [T]. Our **new interval** is $121\le m\le500$ (all even orbital counts from 242 to 1000). The earlier sharp range $16\le m\le27$ and the global ratio below $103/100$ of [T] still apply. This does not close $28\le m\le51$ or $m>500$ for all cuts.

# Reduction

Assume $121\le m\le500$. Transposition reduces to $r\le7$. For $r\le3$ use [R,F,S]. For the others **prove the four cases in order** $r=4,5,6,7$. Write $k=15-r$, $j=(r,k,m-15)$, $b_i=2j_i$. For each such triple, and more generally any three nonnegative half-degrees of sum $m$, set
$$
 F_j=\max |[A_0 A_1 A_2]|^2,\qquad
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
The brackets extract volume and the inputs are unit $b_i$-forms. Counting common pairs gives $f_j$ on the trial inputs $P_{j_i}$. With $*$ the signed conjugate complement, optimizing the first two slots for fixed last slot gives the squared largest singular value of the indicated split of $\Psi=*A_2$. Thus $F=F_j$ is the required maximum and $f=f_j$ the claimed value. Each maximizing $\Psi$ yields a maximizing triple.

Assume a maximizing triple is not simultaneously paired up to phases and a common unitary. Phase it to positive volume. By norming and the one-body derivation on volume [A],
$$
 A_s A_t=\sqrt F\,*A_a,\quad \{s,t,a\}=\{0,1,2\},
 \qquad \sum_i R_1(A_i)=I.
$$
We will get a contradiction using $F\ge f$ and strict bounds specific to the nonpaired case.

# Pair caps and spectrum

Put $U_i=R_2(A_i)$ and $D_i=R_2(*A_i)=I-2L_i+U_i$, where $L_i$ is half the sum of the two actions of $R_1(A_i)$ on the orbitals of a two-form. Thus $L_2=I-L_0-L_1$. We use
$$
 U_i\preceq u_i I,\quad D_i\preceq d_i I,\quad
 u_i=\frac{j_i(m-j_i+1)}m,\qquad
 d_i=\frac{(j_i+1)(m-j_i)}m-\mathbf1_{i=2}\frac{330}{m^2}.
$$
Only the last complement cap is stronger than [R]. Write
$$
 Z=*A_2,\quad D=D_2,\quad c=15(m-14)/m,\quad d=d_2,\quad
 v=\frac{210}{m(m-1)},\qquad y=\frac{49}{10}.
$$

## Nonpairing gives $D\preceq dI$

We use the cap argument of [A, Caps at order two; B, A strict cap] with different constants. All scalar tests below are polynomial sign checks on $m\ge121$ for each $r$. Put
$$
 \sigma=1-\frac{11}{2m},\quad \eta=1-\frac{14}m,\quad
 o_i=\frac{j_i}{m-j_i},\quad p_i=\frac{\binom{j_i}2}{\binom{m-j_i}2},\quad
 z=\frac{3\sigma}{2-\sigma},\quad t=(z-\eta)^2.
$$
Check
$$
 \begin{aligned}
 &\tfrac12<\sigma<1,\quad \sigma^2-\sigma+2\prod_i o_i>0,\quad
 \sigma^2>p_0p_1,\quad \sigma^3>\sigma\sum_{i<k}p_i p_k+2\prod_i p_i,\\
 &0<\eta<\min(1,z),\quad 4\eta-t>0,\quad 4-t>0,\quad
 (4\eta-t)^2>o_0o_1(4-t)^2.
 \end{aligned}
$$
The first line bounds the maximal sum of real paired coefficients by $z$ by [C, Paired overlap]. This uses the tangent condition at the first primitive level, domination by the second level at all higher levels, and exclusion of simultaneous pairing. If the modulus at position 2 reached $\eta$ in any basis, [C] would give a sum at least
$\eta+2\sqrt{(\eta-\sqrt{o_0o_1})/(1-\sqrt{o_0o_1})}>z$
by the second line.

Set $L=m(c-1+\eta^2)/d$ and $J=15(15-d)/14$. Check $y<d<c$, $J>0$, $4J<L$ and $LJ<225$. These are [A, (4), III]. Indeed if the top eigenvalue of $D$ were $d'>d$, take its two-form in canonical coordinates. The sum $S$ of its nonnegative pair weights obeys $d'S^2\le m(c-1+\eta^2)$ by retaining that eigenvector in the test at the equal two-form. On $Z$, let $x,w$ be the mean occupied weight and mean occupied squared weight, counting single occupations by halves as in [B]. Then
$$
 x^2\le15 w,\qquad d'\le15-14w,\qquad d'\le Sx-x^2+w.
$$
Hence $w\le J/15$ and $x\le\sqrt J$. The last upper bound is at most the endpoint value of $\sqrt L x-x^2+J/15$, namely $d-15+\sqrt{LJ}<d$, impossible.

## A common excess bound

For the eigenvalues $\lambda_i$ of $D$, their sum is 435. We have
$$
 \sum_i(\lambda_i-y)_+\le d-y,\qquad
 \operatorname{Tr}[(D-vI)^2(D-yI)]\le(d-v)^2(d-y). \tag{1}
$$
Use [T, The spectral calculation at degree thirty], which applies to any such cap $d$. From $a_{16}=b_{16}=0$ take $i=15,\ldots,2$:
$$
 \beta_i=1-\frac{2(i+1)}{i(m-14+i)},\quad
 a_i=1+\beta_i a_{i+1},\quad b_i=\frac{2(15-i)}i+\beta_i b_{i+1}.
$$
Here $a_i,b_i$ denote recurrence values only. Check $0<\beta_i<1$ and strict positivity of the three coefficients in powers of $s-2$ of
$$
 s[d+(s-1)y-1-a_2]-[s(b_2+28)-28]\,[g(d)+(s-1)g(y)],
 \qquad g(u)=1/[4(u-1)] .
$$
These are the hypotheses for (1); in particular the recurrence uses $d$, not just the ordinary cap.


# Inequalities at a maximum

We use the definitions and row proofs in [B, The identity: row definitions in order] with $j=(r,15-r,m-15)$ and the caps above. We restate the selections, including the exceptional rules. From now on $b_i=2j_i$ are the slot degrees. Use
$$
 T_i(s,t)=\operatorname{Tr}R_i(A_s)R_i(A_t),\qquad
 S_h(s,t)=\sum_{i=0}^{\min(b_s,b_t)}(-1)^i\binom{b_t-i}h T_i(s,t).
$$
Then $T_0=1$, $T_i(s,s)=T_{b_s-i}(s,s)$, $F=S_0(0,1)$. The equations are denoted by
$$
 E_s=\sum_t T_1(s,t)-b_s,\quad s=0,1,2;\qquad
 V_i=S_0(i,2)-F,\quad i=0,1.
$$

## Moving pairs

Move $l$ pairs from $s$ to $a$ to form $j'$. With remaining position $t$ and $h=2l$, norming gives
$$
 F\|\iota_g A_s\|^2=\|g A_a A_t\|^2\le F_{j'}\|\iota_g(*A_a)\|^2
$$
for every $h$-form $g$. Thus on the moves used here
$$
 R_h(A_s)\preceq\alpha R_h(*A_a),\quad
 \alpha=\frac{f_{j'}}{f}
 =\frac{\binom{j_s}l\binom{m-j_s+l}l}{\binom{j_a+l}l\binom{m-j_a}l}. \tag{2}
$$
To justify (2) use the following list. Set
$$
 \mathcal H_s=\{h\ \text{even}:4\le h<b_s,\ \min(h,b_s-h)\le 2r\},
 \qquad s=0,1.
$$

* For $s\to 2$, $s=0,1$, take $h=2$ and all $h\in\mathcal H_s$. The new short entries sum to $15-h/2\le14$. Thus $F_{j'}=f_{j'}$ by the theorems through 28 fermions [U] and $F\ge f$ suffices.
* Use $0\to1$ at $h=2$ throughout. This gives the split at $r-1$, known by [S] and then by the preceding cases here at exactly the same $m$.
* Use $1\to0$ only at $r=7$, $h=2$. This just interchanges 7 and 8. We have $F_{j'}=F$ and $\alpha=1$ without assuming sharpness.

For one pair we use (2) as an operator inequality. For higher moves into 2 we use nonnegative scalar traces
$$
 \alpha S_{b_i-h}(2,i)-T_h(s,i) \tag{3}
$$
by the complement formula [A,B].

## Matrix notation

Use the mixed transfer weights $w_h$ and rectangular projection rows $Q_h$ of [B]. In a pair with $b_s\le b_t$ obtain them by forward and backward substitution, respectively:
$$
\begin{aligned}
 S_i(s,t)&=\sum_{h=0}^i\binom{b_t-h}{i-h}
                  \binom{b_s+b_t-i-h}{b_s-h} w_h(s,t),\\
 T_i(s,t)&=\sum_{h=i}^{b_s}\binom hi^2 Q_h(s,t)\bigg/\binom{2m-b_s-b_t+2h}{h-i}.
\end{aligned}
$$
These rows are nonnegative by the projection formulas of [B,C]. Compute all orders before selecting odd indices. For the square projection Gram put $M_0(s,t)=1$ and
$$
 M_h(s,t)=T_h(s,t)-\sum_{i<h}
 \frac{\binom{b_s-i}{h-i}\binom{b_t-i}{h-i}}{\binom{2m-2i}{h-i}} M_i(s,t).
$$
This projects reductions at order $h$ off the common-index lifts [B].

A compressed even $M_h$ on positions including 0 means the list
$$
 e_i-\frac{g_i}{g_0} e_0,\qquad
 g_i=\binom{j_i}{h/2}\binom{m-j_i}{h/2}
$$
for the included $i\ne0$. All selected orders are at most the degree and its complement on each included position.

### Removal matrices

For omitted $a=0,1,2$ take the other two indices $s<t$, set $p=m-j_a$, and for even $h$ in use put
$$
 \begin{aligned}
 \nu&=(\binom{b_s}h,\binom{b_t}h)^t,\qquad D_0'=\binom{2p}h,\\
 G&=\begin{pmatrix} S_h(t,s)&X\\X&S_h(s,t)\end{pmatrix},
 \qquad X=\sum_{i=h}^{b_s}(-1)^i\binom ih T_i(s,t),\\
 B&=\frac{G-(F-f)\nu\nu^t/D_0'}{f},\qquad
 K_h(a)=\begin{pmatrix}B&\nu\\\nu^t&D_0'\end{pmatrix}-P/\lambda .
 \end{aligned}
$$
Here $P$ is the trace Gram at order $h$ of $A_s,A_t,*A_a$. For its last column use $H_i(y)=S_{b_y-i}(a,y)$ and
$$
 \left(H_h(s),H_h(t),\sum_{i=0}^h(-1)^i\binom{2p-i}{h-i}H_i(a)\right)^t.
$$
To see positivity, use [A, (5)] with the updated bounds. On $h$-forms put
$$
 Wg=gA_a,\qquad N_sg=*((\iota_g A_s) A_t)/\sqrt F,\qquad
 N_tg=*(A_s(\iota_g A_t))/\sqrt F.
$$
The real Hilbert–Schmidt Gram of $N_s,N_t,W$ has leading block $G/F$ and last column $(\nu^t,D_0')^t$. Applying $W^*$ gives the three reductions by norming. Projection off $W$ gives $G/F\succeq\nu\nu^t/D_0'$, so $B\succeq G/F$. The norm bound $\|W\|^2\le\lambda$ then proves $K_h(a)\succeq0$. For $h>4$ only the first diagonal needs to be formed.

The order-two compression uses rows $(1,0,-c_s),(0,1,-c_t)$ with $c_i=\binom{j_i}2/\binom p2$. At order four the scalar compression uses the vector
$$
 \left(1,-\frac{\binom{j_s}3j_t}{j_s\binom{j_t}3},
        \frac{\binom{j_s}3(j_t-j_s)}{j_s\binom p3}\right)^t.
$$
In $K_h(a)$ the bound $\lambda$ on the squared norm of $g\mapsto g A_a$ is $d_a$ at $h=2$ and
$\binom p{h/2}\binom{j_a+h/2}{h/2}/\binom m{h/2}$ otherwise. For $h=4$ this uses [F]. The other uses are only for $a<2$ and $h\in\mathcal H_{1-a}$, so $h/2+j_a\le14$ and [U] supplies the bound. In particular one never charges the cut being proved. Use just the first diagonal at the higher orders, also including this diagonal at four:
$$
 \frac{S_h(t,s)-(F-f)\binom{b_s}h^2/\binom{2p}h}{f}
 -\frac{T_h(s,s)}{\binom p{h/2}\binom{j_a+h/2}{h/2}/\binom m{h/2}} .
$$
Here $s=1-a$, $t=2$ and $h\le b_s,b_t,2p$. In particular, the norming calculation only uses reductions within their degrees.

### Cubic matrices

For cubics, take the definitions of [B, Cubic rows], with
$$
 C_i=U_i-\frac{\binom{j_i}2}{\binom m2}I\ (i=0,1),\quad
 C_2=D_2-vI,\quad h_i=\frac{j_i(m-j_i)}{m-1},\quad
 J_i=C_i-\frac{h_i}{h_0}C_0\ (i=1,2).
$$

With $\mathcal L_{\mathcal V}(Q)_{ij}=\operatorname{Re}\operatorname{Tr}(\mathcal V_i Q\mathcal V_j)$, use $\mathcal C=(C_0,C_1,C_2)$, $\mathcal J=(J_1,J_2)$. For each omitted position $a$, the **cubic group** consists of:

1. The compressed joint Gram of [B] on
$$
 N_i-c_iW-\frac{h_i-c_i h_a}{d_a h_0}W C_0\quad(i=s,t),
 \qquad WJ\quad(J\text{ in }\mathcal J).
$$
   Here $h=2$. As in [B] use $B$ in place of $G/F$ in the leading block; take the cross terms with $WE$ from $W^*N_i=U_i$ and the last block from $W^*W=D_a$.
2. $\mathcal L_{\mathcal J}(U_a)$, then $\mathcal L_{\mathcal C}$ of each of
$$
 d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-j_a)L_a-U_a,\quad(j_a+1)(I-L_a)-D_a .
$$
3. $\mathcal L_{\mathcal C}(\alpha D_a-U_i)$ for the specified one-pair moves $i\to a$ in increasing donor order.

These are positive semidefinite by [B] and (2). The real cubic traces use cyclicity and conjugation, not simultaneous diagonalization.

# The four identities in row order

Use $r=4,5,6,7$ in turn.

1. Take $E_0,E_1,E_2,V_0,V_1$, then $F-f$. For $(0,1),(0,2),(1,2)$ in order append $w_i,Q_i$ alternating on the increasing odd indices from one up to but not including the smaller degree. Append the constant $1$.
2. Append (3) in nested order $s=0,1$, increasing $h\in\mathcal H_s$, $i=0,1$ subject to $h\le b_i$.
3. For each $h=1,\ldots,2r$ take $M_h$ on positions $0,1,2$ at $h=2,3,4$ and $0,1$ otherwise. Compress at even orders only.
4. For $a=0,1,2$ in turn append first, if $a<2$, the first diagonal of $K_h(a)$ at increasing $h\in\mathcal H_{1-a}$. Then for every $a$ append the two-by-two compression of $K_2(a)$ and the scalar compression of $K_4(a)$.
5. For $a=0,1,2$ in turn append the cubic group. Use $0\to1,0\to2,1\to2$ and at $r=7$ also $1\to0$.
6. Append the right side minus the left side of the trace inequality in (1).

The formal coordinates are the constant, the positive-order mixed traces through the smaller degree for each pair, the self traces through $r,\min(k,2r),4$ respectively, and the 35 unordered real cubics on $U_0,U_1,U_2,L_0,L_1$.

# Polynomial check and conclusion

Keep **window30.json.gz** compressed. It contains four JSON lines, each $[r,Y]$ for successive $r=4,5,6,7$. Each member of $Y$ gives an integer polynomial in $m$, **constant term first**. Use them as multipliers in the row order above, taking the lower triangle of each matrix row by row and reflecting. The first five are unrestricted. Take trace products, thus counting off-diagonal terms twice.

The exact checks are:
$$
\begin{array}{c|rrrrr}
r& |Y|&\max\deg Y&\text{blocks}&\text{zero coordinates}&\text{positive coefficients}\\\hline
4&233&222&99&90&20128\\
5&245&218&109&95&21917\\
6&253&266&115&97&28861\\
7&267&308&122&99&35975
\end{array}
$$

* The weighted sum vanishes identically in the formal coordinates, after clearing denominators. The common denominator is positive on $m\ge121$, as verified by substituting $m=121+x$ and checking a positive constant and no negative coefficients. Apply the same test to both numerator and denominator of each strict scalar difference in the cap and spectrum tests.
* Each multiplier block $Y_B$ after the five equations is positive definite on the **closed interval** $121\le m\le500$. For the maximum degree $D_B$ over its entries every coefficient matrix through degree $D_B$ of
$$
 (1+x)^{D_B}Y_B\left(\frac{121+500x}{1+x}\right)
$$
  is positive definite, verified by integer elimination. This includes the leading coefficient $Y_B(500)$ and the constant $Y_B(121)$. All interior points correspond to $x>0$.

At the hypothesized nonpaired maximizer every scalar or trace product after the equations is therefore nonnegative. The constant row contributes strictly positively. This contradicts the identity. Hence all maximizing triples consist of paired powers in common orbitals, up to phases. Taking the complement of the last input gives exactly the equality statement, and the trial realizes it. This finishes the four cases in order.

# Reproduction

In the repository root with Python 3.10 or later, python-flint and preferably gmpy2, run the following with assertions enabled. Keep **verifymiddle66.py** and **replayrange26.py** for imports.

~~~sh
python3 -B verifywindow30.py
python3 -B replaywindow30.py
python3 -B checkwindow30.py
~~~

The first program checks all rational-function identities and signs. The second uses mixed transfer weights, complementary cubics, polarization and move ratios from sorted triples. It checks every integer $m$ in the new interval (144,780 coordinate tests), and reconstructs the sign matrices by homogeneous Horner evaluation with endpoints interchanged and elimination from the opposite corner. The third tests paired spectra with the usual and reduced caps, checks the cap bounds independently at high precision and replays the spectral test by forward products for each possible count. It includes 136 corruption tests.

For discovery, numerical experiments suggested keeping the square projection matrices on both short inputs through their highest common order, and retaining the mixed entries in the other Gram matrices. We scaled different rows by different powers of $m$. Free multiplier entries were fitted in reciprocal dimension, then rounded and the remaining entries solved for over rational functions. An initial solution passed at the fit points but failed between them. We added constraints using differences on a nonuniform grid. No grid estimate is used for the polynomial signs.

# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/9fe10453b8023ad88172cf23c7f35d5ec837bd11/six231.pdf).

* [B] [All even cuts of 26 fermions](https://github.com/DelicateNorman/pc-90157/blob/9fe10453b8023ad88172cf23c7f35d5ec837bd11/ray67.pdf).

* [C] [Rectangular projections and the paired overlap argument](https://github.com/DelicateNorman/pc-90157/blob/9fe10453b8023ad88172cf23c7f35d5ec837bd11/cross42.pdf).

* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/9fe10453b8023ad88172cf23c7f35d5ec837bd11/fourall.pdf).

* [S] [Six-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/9fe10453b8023ad88172cf23c7f35d5ec837bd11/ridge.pdf), Theorem 1.

* [T] [Earlier intervals for 30 fermions and the strict 3% bound](https://github.com/DelicateNorman/pc-90157/blob/9fe10453b8023ad88172cf23c7f35d5ec837bd11/thirty.pdf).

* [U] [All even cuts through 28 fermions](https://github.com/DelicateNorman/pc-90157/blob/9fe10453b8023ad88172cf23c7f35d5ec837bd11/complete28.pdf) and [index of the earlier proofs](https://github.com/DelicateNorman/pc-90157/blob/9fe10453b8023ad88172cf23c7f35d5ec837bd11/README.md).
