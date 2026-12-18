---
title: "The Yang pairing bound at every even cut of 28 fermions"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90157"
---

# Theorem

Let $1\le r<14<m$ be integers. Use the complex exterior algebra on $N=2m$ orbitals, with orthonormal increasing determinants, ordinary exterior multiplication and inner product linear in the second argument. For a form $V$ of degree $b$ define
$$
 V[h]_{I,J}=\langle e_I e_J,V\rangle,\quad |I|=h,\quad |J|=b-h,
 \qquad R_h(V)=V[h]V[h]^* .
$$
For **every** unit twenty-eight-form $\Psi$,
$$
 \lambda_{\max}(R_{2r}(\Psi))\le
 \binom{14}r\binom{m-14+r}r\bigg/\binom mr .
$$
Equality holds precisely at
$$
 P_{14}=\frac{\omega^{14}}{14!\sqrt{\binom m{14}}},\qquad
 \omega=\sum_{i=1}^m e_{2i-1}e_{2i},
$$
up to phase and unitary change of orbitals. There is no pairing assumption on the competing states. The trace of the reduction is $\binom{28}{2r}$ as in [Q].

Transposition exchanges $r$ and $14-r$. The cases $r=1,2,3$ follow from [R,F,S]. The previous results [E,G] settle the remaining cuts through the lower endpoints in the table. We give four polynomial certificates on the **closed** intervals from those endpoints to infinity. This replaces the uniform factor $51/50$ of [U].

$$
\begin{array}{c|c|r|r|c}
 r&\text{split}&\text{trace}&\text{new interval}&\text{earlier result}\\\hline
 4&8/20&3108105&m\ge355&\text{[E]}\\
 5&10/18&13123110&m\ge315&\text{[G]}\\
 6&12/16&30421755&m\ge315&\text{[G]}\\
 7&14/14&40116600&m\ge315&\text{[G]}
\end{array}
$$

The proof uses the trace inequalities of [A,B] with a higher removal order and more comparisons. The order $r=4,5,6,7$ matters. At the middle cut we use a repeated input, a zero projection and a third-moment inequality with a one-body purity correction.

# Maximization

Put $k=14-r$, $j=(r,k,m-14)$, $b_i=2j_i$. For a triple of half-degrees summing to $m$ let
$$
 F_j=\max |[A_0 A_1 A_2]|^2,\qquad
 f_j=\frac{\prod_i(m-j_i)!}{m!\prod_i j_i!}.
$$
Here brackets select volume and $A_i$ range over unit forms of degrees $b_i$. The common pairing powers $P_{j_i}$ give $f_j$ by counting. Write $F=F_j$, $f=f_j$ at the current cut. With signed conjugate complementation $*$, maximizing the squared volume coefficient at fixed $A_2$ gives the largest eigenvalue in the theorem at $\Psi=*A_2$. Conversely every maximizing state occurs in this way.

For $r=7$ take $A_0=A_1=X$ **without changing $A_2$**. Indeed for the symmetric complex bilinear form with this last slot fixed, the modulus on unit inputs $V,W$ is at most the diagonal maximum times
$(\|V+W\|^2+\|V-W\|^2)/4=1$
by polarization. Thus it suffices to prove the equality classification for states arising from such diagonal maximizers.

At each cut, suppose there is a maximizing triple (diagonal as above when required) not consisting of common pairing powers up to phases. Phase for positive volume, keeping the two inputs equal when required. By norming, and by applying a one-orbital occupation as derivation on volume [A],
$$
 A_s A_t=\sqrt F\,*A_a,\qquad \sum_i R_1(A_i)=I,
$$
where $s,t,a$ are distinct in the first relation. The diagonal maximum is a maximum even under variation of just one of the two copies, so the same identities hold. We always have $F\ge f$.

# The two-particle cap and the spectral rows

Put $U_i=R_2(A_i)$ and $D_i=R_2(*A_i)=I-2L_i+U_i$, where $L_i$ is half the sum of the two actions of $R_1(A_i)$ on the orbitals of a two-form. Thus $L_2=I-L_0-L_1$. We use
$$
 U_i\preceq u_i I,\quad D_i\preceq d_i I,\quad
 u_i=\frac{j_i(m-j_i+1)}m,\qquad
 d_i=\frac{(j_i+1)(m-j_i)}m-\mathbf1_{i=2}\frac{330}{m^2}.
$$
Only the last complement cap is stronger than [R]. Write
$$
 Z=*A_2,\quad D=D_2,\quad c=14(m-13)/m,\quad d=d_2,\quad
 v=\frac{182}{m(m-1)},\qquad y=\frac{23}5.
$$

## Nonpairing gives $D\preceq dI$

We use the cap argument of [A, Caps at order two; B, A strict cap] with different constants. All scalar tests below are polynomial sign checks on $m\ge315$ for each $r$. Put
$$
 \sigma=1-\frac{11}{2m},\quad \eta=1-\frac{15}m,\quad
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
The first line bounds the maximal sum of real paired coefficients by $z$ by [C, Paired overlap]. This uses the tangent condition at the first primitive level, domination by the second level at all higher levels, and exclusion of simultaneous pairing. The phase and basis variations used to establish that bound allow the copies in a repeated triple to vary separately. If the modulus at position 2 reached $\eta$ in any basis, [C] would give a sum at least
$\eta+2\sqrt{(\eta-\sqrt{o_0o_1})/(1-\sqrt{o_0o_1})}>z$
by the second line.

Set $L=m(c-1+\eta^2)/d$ and $J=14(14-d)/13$. Check $y<d<c$, $J>0$, $4J<L$ and $LJ<196$. These are [A, (4), III]. Indeed if the top eigenvalue of $D$ were $d'>d$, take its two-form in canonical coordinates. The sum $S$ of its nonnegative pair weights obeys $d'S^2\le m(c-1+\eta^2)$ by retaining that eigenvector in the test at the equal two-form. On $Z$, let $x,w$ be the mean occupied weight and mean occupied squared weight, counting single occupations by halves as in [B]. Then
$$
 x^2\le14 w,\qquad d'\le14-13w,\qquad d'\le Sx-x^2+w.
$$
Hence $w\le J/14$ and $x\le\sqrt J$. The last upper bound is at most the endpoint value of $\sqrt L x-x^2+J/14$, namely $d-14+\sqrt{LJ}<d$, impossible.

## A common excess bound

For the eigenvalues $\lambda_i$ of $D$, their sum is 378. We have
$$
 \sum_i(\lambda_i-y)_+\le d-y,\qquad
 \operatorname{Tr}[(D-vI)^2(D-yI)]\le(d-v)^2(d-y). \tag{1}
$$
Use [H, Input and spectral row], which applies to any such cap $d$. From $a_{15}=b_{15}=0$ take $i=14,\ldots,2$:
$$
 \beta_i=1-\frac{2(i+1)}{i(m-13+i)},\quad
 a_i=1+\beta_i a_{i+1},\quad b_i=\frac{2(14-i)}i+\beta_i b_{i+1}.
$$
Here $a_i,b_i$ denote recurrence values only. Check $0<\beta_i<1$ and strict positivity of the three coefficients in powers of $s-2$ of
$$
 s[d+(s-1)y-1-a_2]-[s(b_2+26)-26]\,[g(d)+(s-1)g(y)],
 \qquad g(u)=1/[4(u-1)] .
$$
These are the hypotheses for (1); in particular the recurrence uses $d$, not just the ordinary cap.


## A lower threshold for the middle cut

Write $\rho=R_1(Z)$ and $P=\operatorname{Tr}\rho^2$. We prove
$$
 \operatorname{Tr}[(D-vI)^2(D-4I)]
 \le (d-v)^2(d-4)+150(P-392/m). \tag{2}
$$
Since $\operatorname{Tr}\rho=28$, $P\ge392/m$. Let $s$ count the eigenvalues above four, relabeled first. For $s=0,1$ the cap suffices. Otherwise $2\le s\le94$.

If $P\ge P_s^*=5/4+17(s-1)/200$, set $G(t)=(t-v)^2(t-4)$. On $[4,y]$ bound $G$ by $G(y)$ and on $[y,d]$ by the secant between the endpoints, since $G$ is increasing and convex on $[4,d]$. By (1) the positive terms sum to at most $G(d)+(s-1)G(y)$. Now $392/m<5/4$ and $G(y)\le y^2(y-4)<150\cdot17/200$, proving (2).

For $P<P_s^*$ we show $\sum_{i=1}^s\lambda_i\le d+4(s-1)$. This suffices since $G(t)\le(d-v)^2(t-4)$ for $4<t\le d$. With corresponding orthonormal eigenvectors $w_i$ of $D$ set $E=\sum_{i=1}^s R_1(w_i)$. As in [T, (5)],
$$
 E\preceq(s/12)I,\qquad E\preceq\frac{\min(27,s)}4\rho.
$$
Indeed $R_1(w_i)\preceq g(\lambda_i)I$ by the single-vector estimate used in [H]. Contracting a common index in $4\sum_{i=1}^s w_i w_i^*\preceq D$ gives the coefficient $27/4$. For the other estimate use $\lambda_i R_1(w_i)\preceq\rho$ from the eigenvector equation as in [T]: contraction on an additional orbital has squared norm bounded by $\|\iota_{w_i}Z\|^2=\lambda_i$ times the squared single-removal norm of $Z$ before division by $\lambda_i^2$.

For ordered words $J$ of length $t$ of the commuting removals $\iota_{w_i}$, let $Z_J$ be their result on $Z$. Write
$$
 M_t=\sum_{|J|=t}\|Z_J\|^2,\qquad
 E_t=\sum_{|J|=t}\langle Z_J,\Gamma(E) Z_J\rangle ,
$$
where $\Gamma(E)$ sums the one-body actions. Thus $M_0=1$, $M_1=\sum_{i=1}^s\lambda_i$, $M_{15}=0$ and $E_0=\operatorname{Tr}E\rho$.

The even and odd argument [L, (4) and following] gives
$$
 M_t^2\le M_{t-1}(M_t+M_{t+1}+E_t/t),\qquad
 E_t\le \gamma_t E_{t-1},\quad 1\le t\le14 ,
$$
where $\gamma_{14}=0$ and $\gamma_t=1+\gamma_{t+1}+(27-2t)s/(12t)$ for $t=13,\ldots,1$. The first inequality is the common pair-removal commutator bound in [L], valid also in odd degree. For the second, diagonalize $E$. Single removals commute with the pair removals, so $E_t$ is the sum of the corresponding masses in degree 27 weighted by the eigenvalues of $E$. In that degree the cost after $t$ removals is at most $(27-2t)s/12$ times the mass. The first inequality gives the successive bounds $\gamma_t$ by downward induction.

Suppose $M_1>d+4(s-1)$. Since $d\ge14\cdot302/315-330/315^2>67/5$, take
$$
 r_1=67/5+4(s-1),\qquad a_0=1,\qquad u_0=\frac{\min(27,s)}4P_s^* .
$$
For each of the 93 counts, for $t=1,\ldots,14$ check $r_t>0$ and put
$$
 a_t=a_{t-1}r_t,\qquad u_t=\gamma_t u_{t-1},\qquad
 r_{t+1}=\frac1{10000}\left\lfloor10000\left(r_t-1-\frac{u_t}{t a_t}\right)\right\rfloor .
$$
The least $r_{15}$ is $1319/2000$ at $s=2$. Indeed $E_t\le u_t$ and the first recurrence gives
$$
 \frac{M_{t+1}}{M_t}\ge\frac{M_t}{M_{t-1}}-1-\frac{E_t}{tM_t}\ge r_{t+1}
$$
whenever $M_t\ge a_t$ and $M_t/M_{t-1}\ge r_t$. The induction would give $M_{15}>0$, impossible. This proves (2).

# Comparisons and row conventions

We use the definitions and row proofs in [B, The identity: row definitions in order] with $j=(r,14-r,m-14)$ and the caps above. We restate the selections, including the exceptional rules. From now on $b_i=2j_i$ are the slot degrees. Use
$$
 T_i(s,t)=\operatorname{Tr}R_i(A_s)R_i(A_t),\qquad
 S_h(s,t)=\sum_{i=0}^{\min(b_s,b_t)}(-1)^i\binom{b_t-i}h T_i(s,t).
$$
Then $T_0=1$, $T_i(s,s)=T_{b_s-i}(s,s)$, $F=S_0(0,1)$. The equations are denoted by
$$
 E_s=\sum_t T_1(s,t)-b_s,\quad s=0,1,2;\qquad
 V_i=S_0(i,2)-F,\quad i=0,1.
$$
Here $E_s$ no longer denotes the cost in the proof of (2).

## Moving pairs

Move $l$ pairs from $s$ to $a$ to form $j'$. With remaining position $t$ and $h=2l$, norming gives
$$
 F\|\iota_g A_s\|^2=\|g A_a A_t\|^2\le F_{j'}\|\iota_g(*A_a)\|^2
$$
for every $h$-form $g$. Thus on the moves used here
$$
 R_h(A_s)\preceq\alpha R_h(*A_a),\quad
 \alpha=\frac{f_{j'}}{f}
 =\frac{\binom{j_s}l\binom{m-j_s+l}l}{\binom{j_a+l}l\binom{m-j_a}l}. \tag{3}
$$
To justify this ratio we use $F\ge f$ and the following **previously established** upper bounds.

* From either short position to 2 take $l=1,2,3,4$. The remaining short half-degrees sum to $13,12,11,10$ respectively. Use [B,L,J,I]. A zero entry has ratio one by complementation.
* For $r=4,5,6$ use only $0\to1$ between the two short slots, and only at $l=1$. This gives the split at $r-1$, already settled by [S], then by the preceding cases here with their finite ranges. In particular when $r=5$ and $315\le m<355$ we use [E], not the first polynomial outside its domain.
* For $r=7$ use $1\to0$ at $l=1$, now covered by the case $r=6$.

For one pair we use (3) as an operator inequality. For higher moves into 2 we use nonnegative scalar traces
$$
 \alpha S_{b_i-h}(2,i)-T_h(s,i) \tag{4}
$$
by the complement formula [A,B].

## Matrix notation

Use $w_h,Q_h$ of [B] for the mixed pairs, computed at all orders before selecting odd indices. $Q_h$ also applies to a repeated pair. The square projection Gram $M_h$ of [B] projects reductions at order $h$ off the common-index lifts. This $M_h$ is unrelated to the masses used in (2). A compressed even $M_h$ on positions including 0 means the list
$$
 e_i-\frac{g_i}{g_0} e_0,\qquad
 g_i=\binom{j_i}{h/2}\binom{m-j_i}{h/2}
$$
for the included $i\ne0$. All selected orders are at most the degree and its complement on each included position.

Use $K_h(a)$ of [B, Removal matrices] with $s<t$ the other positions, $p=m-j_a$. The order-two compression uses rows $(1,0,-c_s),(0,1,-c_t)$ with $c_i=\binom{j_i}2/\binom p2$. At order four the scalar compression uses the vector
$$
 \left(1,-\frac{\binom{j_s}3j_t}{j_s\binom{j_t}3},
        \frac{\binom{j_s}3(j_t-j_s)}{j_s\binom p3}\right)^t.
$$
In $K_h(a)$ the bound on the squared norm of $g\mapsto g A_a$ is $d_a$ at $h=2$ and
$\binom p{h/2}\binom{j_a+h/2}{h/2}/\binom m{h/2}$ otherwise. Orders four and six use [F,S]. At order eight we use only $a<2$ with $j_a\le9$. For $j_a=4,5$ use [S], for 6 use [I], and for $7,8,9$ use [J,L,B]. Thus the calculation **omits** $K_8(1)$ for $r=4$, which would need the very bound being proved. The Gram proof applies verbatim to the first diagonal at order eight: the transferred norm formula of [W, Matrices] holds at all even orders here, and $8\le b_s,b_t,2p$. In particular that diagonal is
$$
 \frac{S_8(t,s)-(F-f)\binom{b_s}8^2/\binom{2p}8}{f}
 -\frac{T_8(s,s)}{\binom p4\binom{j_a+4}4/\binom m4}.
$$

For cubics, take the definitions of [B, Cubic rows], with
$$
 C_i=U_i-\frac{\binom{j_i}2}{\binom m2}I\ (i=0,1),\quad
 C_2=D_2-vI,\quad h_i=\frac{j_i(m-j_i)}{m-1},\quad
 J_i=C_i-\frac{h_i}{h_0}C_0\ (i=1,2).
$$

With $\mathcal L_{\mathcal V}(Q)_{ij}=\operatorname{Re}\operatorname{Tr}(\mathcal V_i Q\mathcal V_j)$, use $\mathcal C=(C_0,C_1,C_2)$, $\mathcal J=(J_1,J_2)$ except at the middle cut. For each omitted position $a$, the **cubic group** consists of:

1. The compressed joint Gram of [B] on
$$
 N_i-c_iW-\frac{h_i-c_i h_a}{d_a h_0}W C_0\quad(i=s,t),
 \qquad WJ\quad(J\text{ in }\mathcal J).
$$
   As in [B] this uses the enlarged leading block, including on the repeated inputs.
2. $\mathcal L_{\mathcal J}(U_a)$, then $\mathcal L_{\mathcal C}$ of each of
$$
 d_a I-D_a,\quad u_a I-U_a,\quad
 (m+1-j_a)L_a-U_a,\quad(j_a+1)(I-L_a)-D_a .
$$
3. $\mathcal L_{\mathcal C}(\alpha D_a-U_i)$ for the specified one-pair moves $i\to a$ in increasing donor order.

These are positive semidefinite by [B] and (3). The real cubic traces use cyclicity and conjugation, not simultaneous diagonalization.

# The four identities in row order

## Unequal cuts: $r=4,5,6$ in turn

1. Take $E_0,E_1,E_2,V_0,V_1$, then $F-f$. For $(0,1),(0,2),(1,2)$ in order append $w_i,Q_i$ alternating on the increasing odd indices from one up to but not including the smaller degree. Append the constant $1$.
2. Append (4) in nested order $s=0,1$, $h=4,6,8$, $i=0,1$. Skip the single case $r=4,s=i=0,h=8$.
3. For each $h=1,\ldots,2r$ take $M_h$ on positions $0,1,2$ at $h=2,3,4$ and $0,1$ otherwise. Compress at even orders only.
4. For $a=0,1,2$ in turn append first, if $a<2$, the first diagonal of $K_h(a)$ at $h=4,6,8$, omitting $h=8$ for $(r,a)=(4,1)$. Then for every $a$ append the two-by-two compression of $K_2(a)$ and the scalar compression of $K_4(a)$.
5. For $a=0,1,2$ in turn append the cubic group. The moves used are $0\to1,0\to2,1\to2$.
6. Append the right side minus the left side of the trace inequality in (1).

The formal coordinates are the constant, the positive-order mixed traces through the smaller degree for each pair, the self traces through $r,\min(k,2r),4$ respectively, and the 35 unordered real cubics on $U_0,U_1,U_2,L_0,L_1$.

## Middle cut: $r=7$

Use $A_0=A_1=X$, $A_2=Y$ and identify the copies in the trace variables. Count both copies in sums. The additional equation $Q_{13}(0,2)=0$ is [W, The split into two fourteens]. Indeed $Y=*(X^2)/\sqrt F$ up to phase, so
$$
 F T_{14}(0,2)=\|X^3\|^2,\qquad
 F T_{13}(0,2)=\sum_i\|(\iota_{e_i}X)X^2\|^2
               =\frac{42}9\|X^3\|^2.
$$
The last equality differentiates $X^3$ and counts occupations. In $Q_{13}$ one subtracts $196 T_{14}/42$ from $T_{13}$, so the equality holds even if $X^3=0$.

1. Take $E_0,E_2,V_0,Q_{13}(0,2)$, then $F-f$. Append $Q_i(0,0)$ on increasing odd indices 1 through 13. Then on $(0,2)$ for those indices append $w_i$ followed, unless $i=13$, by $Q_i$. Append $1$.
2. Append (4) for $s=i=0$, $h=4,6,8$.
3. Take $M_1(0,0)$, then $M_2,M_3,M_4$ on positions $0,2$, compressing at even orders. Append $M_h(0,0)$ at $h=5,7,9,11,13$.
4. Use the first diagonals of $K_4(0),K_6(0),K_8(0)$, the two-by-two compression of $K_2(0)$, the scalar compression of $K_4(0)$, then the first diagonal of the compression of $K_2(2)$.
5. Use the cubic groups for $a=0,2$ with $\mathcal C=(C_0,C_2)$ and $\mathcal J=(J_2)$. For $a=2$ omit the second removal combination in item 1 of that group. Use only the moves $1\to0$ and $0\to2$.
6. Append the right side minus the left side of (2).

Here the 36 formal coordinates are the constant, 14 mixed traces, self traces through 7 and 4, and the ten unordered real cubics on $U_0,U_2,L_0$. In the raw identity we use
$$
 P-392/m=T_1(2,2)-b_2^2/N ,
$$
since $\rho=I-R_1(Y)$. In the transfer replay we use $\rho=2R_1(X)$, giving $4(T_1(0,0)-98/m)$. The difference of the raw and replay expressions is exactly $E_2-2E_0$. Thus when using the latter expression in (2), add $150$ times the last multiplier to the multiplier on $E_2$ and subtract $300$ times it from that on $E_0$.

# Exact contradiction

The file **complete28.json.gz** contains a compressed JSON array of four lists in increasing order of $r$. Each list gives integer polynomials in $m$ in the row order above. A polynomial is the array of coefficients starting at the constant (empty for zero). For a matrix take the lower triangle row by row and reflect. Pair by trace, counting off-diagonal entries twice. Here are the exact checks:

$$
\begin{array}{c|r|r|r|r|r|r}
 r &\text{polynomials}&\text{max degree}&\text{blocks}&
 \text{identities}&\text{cleared row degree}&\text{sign matrices}\\\hline
 4&224&170&90&88&75&13789\\
 5&232&161&96&92&74&14018\\
 6&238&190&100&94&68&17691\\
 7&90&116&55&36&62&5761
\end{array}
$$

* The scalar hypotheses for (1) and the caps use 45 strict comparisons per case. For each positive rational expression in lowest terms both numerator and denominator have positive constant term and nonnegative higher coefficients in $m-315$ with the denominator chosen positive. The checks in (2) use the separate finite recurrence.
* In each row system clear the rational-function denominators by their polynomial least common multiple, positive by the same coefficient check. Multiply by the listed polynomials and sum. Every formal coordinate has identically zero polynomial coefficient, including the constant.
* The five equation multipliers (four at the middle) are unrestricted. Each remaining scalar or matrix multiplier $Y$ is positive definite on its stated interval. Indeed let $D$ be the maximum diagonal degree and $d_i'$ the individual diagonal degrees. Apply the diagonal congruence with factors $m^{(D-d_i')/2}$. Check that the resulting powers multiplying nonzero entries are integers and the resulting degrees at most $D$. Expand in $m-m_0$ with $m_0=355$ for $r=4$, $315$ otherwise. Check every coefficient matrix from order zero through $D$ by integer elimination. They are all positive definite. The constant coefficient already gives strict positivity, including at $m_0$.

Thus the weighted sum at a putative nonpaired maximum must be zero and yet is strictly positive: all terms after the equations are nonnegative, with a strictly positive multiplier on the constant $1$. The contradiction completes each cut, in the indicated order. The trial powers attain the sharp values. At the middle cut the fixed last slot argument proves the state classification as well. This proves the theorem.

# Reproduction and additional checks

Use Python 3.10 or later with assertions enabled, python-flint, and preferably gmpy2. Keep the data compressed. Run the following in the repository root, including **verifymiddle66.py** and **replayrange26.py** for arithmetic routines. No preceding data files are read by these tests.

* **verifycomplete28.py** checks all four identities symbolically, the translated signs above and the scalar comparisons, including the rounded recurrence.
* **replaycomplete28.py** uses mixed transfer weights, complementary two-body operators for cubic generators, polarization and alternating projection formulas. It checks 270 consecutive integers starting at each lower endpoint, 83700 coordinate checks. For comparison the degree after clearing in the raw basis is at most $258$ including the multiplier. The replay also rebuilds all 51259 translated sign matrices by binomial expansion with reversed coefficient order, testing from the opposite corner, and evaluates the purity recurrence without rounding. The unrounded minimum is between $0.6604$ and $0.6605$ at $s=2$.
* **checkcomplete28.py** checks 128 inequalities at 110 decimal digits and 2592 spectral counts. It compares the paired spectrum using both ordinary caps and the deliberately inapplicable strict cap. It also computes $T_{13}$ and $T_{14}$ directly on a complex unnormalized test with $Y=*(X^2)$, obtaining $74592$ and $15984$. It detects 138 corruptions, including omission of the conversion between the two expressions for purity.

For discovery we started from [B], tried simultaneous comparisons, then ordered the unequal cuts so fewer comparisons were needed. A numerical obstruction concentrated on an order-eight self trace suggested adding the corresponding removal bound. One initial multiplier for the first cut became negative between grid points. The earlier proof through 710 orbitals allowed us to start at $m=355$, where we checked all translated coefficients afresh. For the middle cut, retaining the third and fourth self traces of the long input, scaling their deviations by powers three and four of $m$ in the search, and allowing a purity correction made a limiting search feasible. We fitted free entries in reciprocal dimension, rounded, and solved the remaining equations over rational functions. The proof uses no interpolation of signs from sample points.
# References

[Q] [Problem PC-90157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90157) and [proposal #1816](https://github.com/OpenRSI-Foundation/physics-commons/issues/1816). [R] Reuvers, [An algorithm to explore entanglement in small systems](https://arxiv.org/pdf/1711.07943v3), Theorem 5.5, Conjecture 5.6, Lemma 5.7.

Zhang and Cui, preceding parts of [#2431](https://github.com/OpenRSI-Foundation/physics-commons/issues/2431) used here:

* [A] [Trace rows, two-particle caps and shared cubics](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/six231.pdf).
* [B] [All even cuts of 26 fermions](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/ray67.pdf).
* [L] [All even cuts of twenty-four](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/exact66.pdf).
* [I] [Every even cut of twenty](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/strip67.pdf).
* [J] [Every even cut of twenty-two](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/close56.pdf).
* [W] [Every even cut of 28 through 352 orbitals](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/all28.pdf).
* [T] [Ten out of 26 in every allowed even dimension](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/ten26.pdf).
* [C] [Rectangular projections and the paired overlap argument](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/cross42.pdf).
* [F] [Four-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/fourall.pdf).
* [S] [Six-particle theorem](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/ridge.pdf), Theorem 1.
* [G] [All even cuts of 26 and 28 through 630 orbitals](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/range630.pdf).
* [E] [Eight out of 28 through 710 orbitals](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/eight28.pdf).
* [H] [Ten out of 28 and the spectral test](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/ten28.pdf).
* [U] [The earlier uniform factor for 28](https://github.com/DelicateNorman/pc-90157/blob/9c16afea1aea5812eceb7310899012ad9f1298b2/jointbound28.pdf).
