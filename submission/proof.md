# Two messages suffice for three maximally entangled states in every dimension at least 140

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90312 / Partial solution / 18 December 2026

## 1. Result and strategy

Write $\operatorname{vec}(U)=\sum_b |b\rangle\otimes U|b\rangle$.
Consider one copy of a state drawn from the known triple
$\operatorname{vec}(U_i)/\sqrt d$, where the $U_i$ are unitaries on
$\mathbb C^d$ and $\operatorname{tr}(U_i^*U_j)=d\delta_{ij}$.

**Theorem.** For every $d\ge140$, Alice can send a finite outcome to Bob,
Bob can send one back, and Alice can identify the state with certainty.
No shared resource beyond the input is required. Alice's initial POVM
can have at most $d^2$ outcomes and effects of rank at most four.

For a triple-specific refinement let $m$ be the real dimension spanned
by the Hermitian real and imaginary parts of the three $U_i^*U_j$,
$i<j$. These are $(A+A^*)/2$ and $(A-A^*)/(2\mathrm i)$ for each
relative $A$. The following sufficient conditions use rank bound $r$:

| Restriction | $r$ | Sufficient dimension |
|:--|:--:|--:|
| All triples ($m\le6$) | 4 | $d\ge140$ |
| $m\le5$ | 4 | $d\ge135$ |
| $m\le4$ | 3 | $d\ge74$ |
| $m\le3$ | 3 | $d\ge70$ |

The general case of [1] in $5\le d\le139$ is not resolved by this
theorem. We count messages as in [2]; announcing the final label
to Bob as well would cost at most one more.

**Relation to earlier work.** Lim [2, Theorem 1] proves a two-message
theorem for general lists at sufficiently large dimension, with
unspecified universal constants. We use the pair reduction idea of
[2, Proposition S2], but replace the balanced projective partition
by an ensemble of thin matrices. The argument below gives a numerical
cutoff directly, without estimating the constants of that partition theorem.
It also uses a different sufficient test for the pair decomposition.
Nathanson [3, Theorem 1] gives triples requiring more than one message
in every even dimension at least four and every dimension $2\bmod 3$
at least five. Thus in those dimensions above our cutoff the worst-case
number of messages is exactly two.

**Proof plan.** A single additional traceless test will let us turn a
one-branch existence theorem into a full POVM by separation. We control
the branch by a trace of second derivatives, replacing a few excluded
directions so an unknown multiplier cancels. The other ingredient is
a ball in a linear space of Gram matrices, small enough to permit Bob
to leave at most two states alive. The same ball estimate also controls
the cost of replacing directions.

\newpage

## 2. A ball of decodable Gram matrices

Take $r=3$ or $4$ throughout. Work on Hermitian $3r$ by $3r$ matrices
with inner product $\operatorname{tr}(YZ)$ and Frobenius norm.
Let $\mathcal L$ consist of matrices with three equal diagonal
$r$ by $r$ blocks and traceless off-diagonal blocks. Let $\Pi$
be orthogonal projection onto $\mathcal L$. Write $\mathcal K$ for
sums of positive semidefinite matrices supported on block pairs.
A singleton can be included in a pair. The cone is closed: in a
convergent sequence of sums, all three positive summands have bounded
trace, so take simultaneous subsequential limits. Its dual consists
exactly of matrices $Y$ with every two-block principal compression
positive semidefinite. Set
$$
 a=1-\frac{2}{3r},\qquad b=\frac{1}{3a}=\frac r{3r-2}.
$$

**Lemma 1.** For $Y\in\mathcal K^*$, $\|\Pi Y\|_F^2\le
a(\operatorname{tr}Y)^2$. Consequently, if $Z\in\mathcal L$ and
$\|Z-I_{3r}\|_F^2\le 3b$, then $Z\in\mathcal K$.

**Proof.** For any positive two-block compression write
$$
 \begin{pmatrix} A&C\\ C^*&B\end{pmatrix}
 =\binom P Q\begin{pmatrix}P^*&Q^*\end{pmatrix}.
$$
Let $p_i,q_i$ be the columns of $P^*,Q^*$ and $h_{ij}=p_i\wedge q_j$,
using the determinant inner product on exterior squares. Expanding
the two determinants gives
$$
 \begin{aligned}
 \sum_{ij}\langle h_{ij},h_{ji}\rangle
 &=\operatorname{tr}(AB)-|\operatorname{tr}C|^2,\\
 \sum_{ij}\|h_{ij}\|^2&=\operatorname{tr}A\operatorname{tr}B-\|C\|_F^2 .
 \end{aligned}
$$
The first sum is at most the second by Cauchy--Schwarz. Also the second
is nonnegative. Hence
$$
 \|C\|_F^2-|\operatorname{tr}C|^2/r
 \le\operatorname{tr}A\operatorname{tr}B-\operatorname{tr}(AB)/r .
$$
Put $A_i=Y_{ii}$, $t_i=\operatorname{tr}A_i$, $T=\sum_i t_i$.
Projection averages the diagonals and removes the scalar part of
each other block. Since $1/3-1/r\ge0$ and
$0\le\operatorname{tr}(A_iA_j)\le t_i t_j$, we get
$$
 \begin{aligned}
 \|\Pi Y\|_F^2
 &\le \tfrac13\|\textstyle\sum_i A_i\|_F^2
 +2\sum_{i<j}(t_it_j-\operatorname{tr}(A_iA_j)/r)\\
 &\le \tfrac13\sum_i t_i^2+
 2(1-1/r)\sum_{i<j}t_i t_j\le aT^2.
 \end{aligned}
$$
The last step uses $\sum_i t_i^2\ge T^2/3$. Now
$\langle Y,Z\rangle\ge T-\sqrt a\,T\|Z-I\|_F\ge0$.
Closed-cone separation proves the claim, including equality. $\square$

\newpage

## 3. Balanced thin matrices

Fix an arbitrary additional traceless Hermitian $H$. Choose a real
basis $B_1,\ldots,B_p$ for the span of $H$ and the $m$ independent
tests in §1. Thus $p\le m+1<2r$ in the corresponding row of the table.
For $X\in\mathbb C^{d\times r}$ set
$$
 W_X=[U_1X\ U_2X\ U_3X],\quad Z_X=W_X^*W_X,\quad
 P_X=W_XW_X^*,\quad \ell_j(X)=\operatorname{tr}(B_jXX^*).
$$
The three diagonal blocks of $Z_X$ are $X^*X$. When all $\ell_j$
vanish, $Z_X\in\mathcal L$ and $\operatorname{tr}(HXX^*)=0$.

**Lemma 2.** There is a nonzero $X$ with all $\ell_j(X)=0$ and
$\|Z_X-I_{3r}\|_F^2\le3b$ if
$$
 d\ \ge\ \frac{3r(r-b)+2p(1-b/r)}{b}.                    \tag{1}
$$

**Penalty and scaling.** For each positive integer $n$ minimize
$$
 F_n(X)=\tfrac13\|Z_X-I_{3r}\|_F^2+n\sum_j\ell_j(X)^2
 = r-2t+\tfrac13\operatorname{tr} P_X^2+n\sum_j\ell_j(X)^2,
 \qquad t=\|X\|_F^2 .
$$
The quartic dominates $t^2/r$ by $\operatorname{tr}Z_X=3t$,
so a minimizer exists. Varying the real scale at a minimizer gives
$$
 \tfrac13\operatorname{tr}P_X^2+n\sum_j\ell_j(X)^2=t,\qquad
 F_n(X)=r-t=:s,\qquad 0\le s\le r.                        \tag{2}
$$

**Second variation.** Regard the matrix domain as real Euclidean with
inner product $\Re\operatorname{tr}D^*E$. On the subspace $\mathcal T$
where all $\Re\operatorname{tr}(D^*B_jX)=0$, the coefficient of
$h^2$ in $F_n(X+hD)$, divided by two, is
$$
 Q(D)=\operatorname{tr}(MDD^*)+q(D)\ \ge0,\qquad
 q(D)=\tfrac16\|W_XW_D^*+W_DW_X^*\|_F^2,
$$
$$
 M=-I_d+\tfrac13\sum_i U_i^*P_XU_i+n\sum_j \ell_j(X)B_j,
 \qquad \operatorname{tr}M=3t-d .
$$
Indeed $P_{X+hD}=P_X+h(W_XW_D^*+W_DW_X^*)+h^2P_D$; the squared
first derivatives from the penalty vanish on $\mathcal T$.
Use the displayed formula to define $Q$ on the full domain, without
assuming positivity off $\mathcal T$.

**Full real trace.** Over the real orthonormal basis of matrix units
and their $\mathrm i$ multiples, $\sum DD^*=2rI_d$ and
$\sum Z_D=2dI_{3r}$ by trace orthogonality. In $q(D)$ the term
$\Re\operatorname{tr}((W_XW_D^*)^2)/3$ cancels between $D$ and
$\mathrm i D$; the other term is $\operatorname{tr}(Z_XZ_D)/3$.
Hence, in any real orthonormal basis,
$$
 \sum_D Q(D)=2r(3t-d)+2dt=6rt-2ds.                         \tag{3}
$$

\newpage

**Replacing missing directions.** Use a basis adapted to $\mathcal T$.
At most $p$ unit normals $N$ were excluded. For each, spectrally
decompose $NN^*=\sum_l w_l y_l y_l^*$ with unit $y_l$, $w_l\ge0$,
$\sum_l w_l=1$. For each $y_l$ there is a unit $v_l\in\mathbb C^r$
with $D_l=y_l v_l^*\in\mathcal T$: the homogeneous real system has
at most $p<2r$ equations. Thus
$$
 Q(N)\ge\operatorname{tr}(MNN^*)=
 \sum_l w_l\operatorname{tr}(MD_lD_l^*)\ge-\max_{\|D\|_F=1}q(D).
$$
This replacement controls the unknown multiplier without any regularity
or conditioning hypothesis on the constraints. By (3),
$$
 2ds\le 6rt+p\max_{\|D\|_F=1}q(D).                        \tag{4}
$$

**Passing to a balanced matrix.** Take a converging subsequence of the
minimizers using (2). All $\ell_j$ vanish in the limit. Use $X,t,s$
now for the limits and $Z=Z_X$. Then $\|Z-I\|_F^2\le3s$ and
$\|Z-(t/r)I\|_F^2\le 3s(1-s/r)$ by subtracting the scalar component.
Equation (4) persists by continuity on the compact unit sphere.
For unit $D$ put $Y=Z_D/3$. This is positive of trace one and hence
belongs to $\mathcal K^*$. By Lemma 1,
$$
 \begin{aligned}
 q(D)&\le\tfrac23\|W_XW_D^*\|_F^2=2\langle Z,Y\rangle\\
 &\le 2\left(1-s/r+\sqrt{3s(1-s/r)(a-1/(3r))}\right)=:2L(s).
 \end{aligned}
$$
Here $\|\Pi Y-I/(3r)\|_F^2\le a-1/(3r)$, and only the limiting
$Z$ needs to lie in $\mathcal L$. Consequently
$$
 ds\le 3r(r-s)+pL(s).                                     \tag{5}
$$
If $s>b$, divide by $s$. The resulting right hand side is strictly
decreasing on $(0,r]$: its terms are positive multiples of
$1/s-1/r$ and its square root (the latter can be absent).
Since $3ab=1$, $L(b)=2(1-b/r)$, contradicting (1).
Thus $s\le b<r$ and $t>0$, proving Lemma 2. $\square$

**Arithmetic.** For $r=4$, $b=2/5$, (1) requires $d\ge108+9p/2$.
For $r=3$, $b=3/7$, it requires $d\ge54+4p$. Substituting
$p\le7,6,5,4$ in the respective rows and rounding up gives the table.
No assertion of necessity is made for these thresholds.

\newpage

## 4. An exact finite protocol

**Alice's complete measurement.** Let $\mathcal E$ consist of
$XX^*/t$ with $t=\|X\|_F^2\in[r-b,r]$, $Z_X\in\mathcal L$ and
$\|Z_X-I\|_F^2\le3b$. These constraints do not involve $H$. The set
is compact. For **every** traceless Hermitian $H$, Lemma 2 supplies
an $E\in\mathcal E$ with $\operatorname{tr}(HE)=0$.
Therefore $I_d/d\in\operatorname{conv}\mathcal E$: otherwise a strict
separating functional, made traceless by subtracting its scalar part,
contradicts the test. Here the convex hull is compact by Carathéodory's
theorem in the trace-one affine space; equivalently, eliminate affine
dependencies until at most $d^2$ terms remain, and use compactness of
the finite product with the simplex.

Write $I_d/d=\sum_a p_a X_a X_a^*/t_a$ with at most $d^2$ terms,
omitting zero weights. Alice uses one Kraus operator per outcome,
$$
 K_a=\sqrt{d p_a/t_a}\, X_a^{\mathsf T}:\mathbb C^d\to\mathbb C^r .
$$
Their effects sum to $I_d$ by transposition. Outcome $a$ has probability
$p_a$ for every input and leaves $\operatorname{vec}(U_i X_a)/\sqrt{t_a}$.
Alice sends $a$. Write $X=X_a$ and $W=W_X$.

**Bob's reduction.** By Lemma 1, $Z=W^*W=\sum_e R_e$ where $R_e$
is positive and supported on pair $e$ among the three labels. A sum of
terms on the same pair is grouped into one term; this ensures that its
cross block is the entire corresponding cross block of $Z$. With
$W^+$ the Moore--Penrose inverse, Bob uses effects
$$
 F_e=(W^+)^*R_e W^+,\qquad F_\perp=I_d-WW^+ .
$$
They are positive and sum to the identity. Since $0\le R_e\le Z$,
$\ker W\subseteq\ker R_e$, so $W^*F_e W=R_e$ even if $W$ is singular.
The perpendicular outcome is null on all inputs. On outcome $e$
Bob applies the single Kraus operator $\sqrt{F_e}$. Labels outside $e$
vanish by their zero diagonal blocks. The surviving two pure vectors
have inner product proportional to the trace of the cross block, zero
by $Z\in\mathcal L$. This is the pair step of [2] with possibly
nonisometric columns and a support inverse.

**Feedback.** Bob starts the orthogonal-pair protocol [4]. In detail,
for two surviving matrices $V_i=\sqrt{F_e}U_iX$, $V_j=\sqrt{F_e}U_jX$,
$V_jV_i^*$ is traceless. Choose an orthonormal basis $u_x$ in which
its diagonal vanishes. Such a basis exists: the numerical range
contains the average of diagonal entries by convexity; compress to
the complement of the first zero vector and repeat. For completeness,
convexity reduces to the span of any two vectors. In dimension two
the values of a matrix are an affine real-linear image of the unit
Bloch sphere into the plane, equal to the image of the ball because
the linear part has a kernel. Bob measures in this basis. The two
vectors left on Alice are orthogonal since their overlap is
$u_x^* V_jV_i^* u_x$. Bob sends $(e,x)$ in one message and Alice
measures the orthogonal alternatives. Zero vectors require no label;
assign any impossible events and unused local complements arbitrarily
to complete the POVMs. This proves the theorem.

\newpage

## 5. Checks and scope

All limits in §3 are taken in a fixed matrix space to prove existence
of exact branch data. The implemented protocol has no limiting steps.
For algebraic input, one may also describe the finite choices by real
polynomial feasibility: impose the ensemble conditions in §4, the
three positive pair summands per branch and the indicated basis and
readout equations, padding with zero outcomes. Efficiency is not asserted.

**A boundary test.** Put $f=\operatorname{diag}(1,0,\ldots,0)$.
For $\sigma=\pm1$ let $Y$ have diagonal blocks $f$ and other
blocks $-\sigma f$. This is in the dual cone, with
$\|\Pi Y\|_F^2=3+6(1-1/r)=9a$. Take $Z=I-b\Pi Y$: diagonal blocks
$G=I_r-b f$ and other blocks $C=\sigma b(f-I_r/r)$.
Then $\|Z-I\|_F^2=3b$ and $\operatorname{tr}(YZ)=0$.
Each pair can be assigned diagonal blocks $G/2$ because
$|C_{11}|=(1-b)/2$ and $|C_{jj}|=1/(3r-2)<1/2$ for $j>1$.
The negative sign makes $Z$ singular on the three first coordinates.
The positive sign gives positive definite $Z$; increasing $C$ by a
factor just above one keeps positivity but makes $\operatorname{tr}(YZ)<0$.
Thus the radius is sharp in $\mathcal L$. This is not a lower bound
for LOCC discrimination.

**A separate eight-dimensional protocol.** To exercise singular support
in an actual LOCC tree, let $U_i$ have two real four-dimensional
diagonal blocks, each left multiplication by a unit quaternion.
In the two blocks respectively use the following lists in order:
$$
 (1,(-1+\sqrt3\,\mathrm i)/2,(-1-\sqrt3\,\mathrm i)/2),\qquad
 (1,(1+\sqrt3\,\mathrm i)/2,1/2+\mathrm i/(2\sqrt3)+\sqrt{2/3}\,\mathrm j).
$$
Here $\mathrm i,\mathrm j$ are quaternion units. Pairwise real inner
products are $-1/2$ and $1/2$, so taking one matching coordinate from
each block gives a balanced sector. Indeed right multiplication by the
chosen coordinate unit is orthogonal. Alice projects onto the four
such sectors. Every $W$ has identity diagonal Gram blocks and cross
blocks $\operatorname{diag}(-1,1)/2$, hence rank five. For each
$i<j$ and sign $u=\pm1$, let $g$ have blocks $(1,u)/2$, $(-1,u)/2$
on $i,j$ respectively and zero elsewhere (as columns). Summing $gg^*$
over the six choices gives the Gram. Bob's corresponding vectors are
$(W^+)^*g$; complete with $F_\perp$. Alice distinguishes the two
orthogonal blocks of $g$. The accompanying certificate expands
the tree into 52 product terms including four null outcomes.
It certifies this example only, not the dimension threshold.

## Sources

1. Q. Qian, [PC-90312 proposal and candidate checks](https://github.com/OpenRSI-Foundation/physics-commons/issues/2889).
2. Y. Lim, [Polynomial separation between one-way and two-way LOCC in discrimination of maximally entangled states](https://arxiv.org/abs/2610.04288), Theorem 1 and Supplement S I, Proposition S2.
3. M. Nathanson, [Three maximally entangled states can require two-way local operations and classical communication for local discrimination](https://arxiv.org/abs/1310.4220), Theorem 1.
4. J. Walgate, A. J. Short, L. Hardy and V. Vedral, [Local distinguishability of multipartite orthogonal quantum states](https://arxiv.org/abs/quant-ph/0007098).
