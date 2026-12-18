# How far must a 13-dimensional nine-qubit code move?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Physics Commons PC-90298 / Partial solution / 18 December 2026

## 1. Results

Suppose $P$ is a rank-$K$ quantum code projector on nine qubits,
$K=13$, detecting every Pauli of weight at most two:
$PEP=c_E P$. Pauli labels use representatives from $\{I,X,Y,Z\}^{\otimes9}$ unless specified.
Purity means $c_E=0$ at weights one and two.
We impose no purity or construction assumption. We give quantitative
necessary conditions for this remaining case of [1].

**Theorem 1.** Let $Q$ be the projector onto **any** simultaneous
eigenspace of four independent commuting Pauli checks (rank 32).
Then
$$
            \frac{\operatorname{Tr}(PQ)}{13}<\frac{25}{26}.
                                                               \tag{1}
$$
In particular, at most three independent Pauli checks can act as
scalars on the whole code. The proof is analytic and uses a parity
constraint on the error syndromes twice.

**Theorem 2.** For three independent commuting checks there are
at most seven local syndrome patterns left for exact containment,
listed in §6 up to equivalence. For six excluded patterns of §6,
$\operatorname{Tr}(PQ)/13\le1-1/454$ for the rank-64 eigenspace
projector. The proof includes small integer certificates with
an exhaustive verification over Pauli labels.

**Theorem 3.** Let $Q_0$ project onto the known 12-dimensional
code of Yu, Chen, Lai and Oh [2]. Then
$$
       12-\operatorname{Tr}(P Q_0)
            \ \ge\ \frac{12-4\sqrt{7/85}}{28}>\frac38 .       \tag{2}
$$
For a pure $P$ the right side can be replaced by $3/7$. Thus
even the best 12-dimensional subspace of $P$ has a positive
overlap deficit from this construction.

All three theorems hold with the comparison spaces rotated by
arbitrary single-qubit unitaries and permuted. Conjugate $P$
instead: the linear span of errors of weight at most two is
preserved, and so is purity. Independence of checks means binary
independence modulo scalar phases. A scalar action on a nonzero
code forces pairwise commutativity.

Rigby, Olivier and Jarvis [3] treated codeword stabilized codes by
graph search. The rational SDP table of Anglès Munné and Huber [4]
leaves 12–13. The results here concern **all** potential rank-13
codes but do not prove their existence or nonexistence.

\newpage

## 2. Keeping the slack in the enumerator bound

Let $\chi_E(F)$ be $+1$ for commuting labels and $-1$ otherwise.
Define $a_F=(\operatorname{Tr}(PF))^2$ and let $A_i$ sum $a_F$
over weight $i$. Write $B_j=\sum_{\mathrm{wt}(E)=j}\operatorname{Tr}(PEPE)$.
We have
$$
 512\,\operatorname{Tr}(PEPE)=\sum_F\chi_E(F)a_F,\qquad
 \sum_F a_F=512K,\qquad KB_j=A_j\quad (j=0,1,2).
                                                               \tag{3}
$$
The first two follow by expanding $P$ in the orthogonal Pauli
basis. The third follows from detection, with
$c_E=\operatorname{Tr}(PE)/K$. Spin flip
$\widetilde P=Y^{\otimes9}\overline P Y^{\otimes9}$ changes each
Pauli coefficient by the sign of its weight parity. Hence
$S_0=\operatorname{Tr}(P\widetilde P)=\sum_i(-1)^i A_i/512\ge0$.

Use the polynomial from the proposal [1]. For fixed $F$ of
weight $i$, the sum of $\chi_E(F)$ over weight $j$ is
$K_j(i)=[t^j](1+3t)^{9-i}(1-t)^i$ by the single-site signs.
The identity
$$
        10+2K_1(i)+K_2(i)-4(-1)^i
                          =8(i-7)^2-4-4(-1)^i
$$
applied to $10B_0+2B_1+B_2-4S_0$ gives exactly
$$
  \frac{85}{208} A_1+\frac{31}{104} A_2+\frac{A_3}4+
   \frac{A_4}8+\frac{A_5+A_9}{16}+4S_0=\frac{13}4 .          \tag{4}
$$

Let $\mathcal E$ consist of identity and the 27 single-site Paulis,
and $W$ be an isometry onto $P$. The columns of the maps $EW$,
$E\in\mathcal E$, have Gram matrix $G\otimes I_K$ for
$G_{EF}=\operatorname{Tr}(PE^\dagger F)/K$. In particular
$$
     \|G-I\|_{\rm HS}^2=\frac{4A_1+2A_2}{169}\le\frac{16}{85}.
                                                               \tag{5}
$$
Each weight-one label occurs up to phase in four ordered products
(identity with that label or the other two axes), and weight two
in two. Use (4), taking the larger ratio of objective to coefficient.
Thus $G>\tfrac12 I$, giving 364 independent error images. Also
$A_2/169\le2/31$, which we use for a set of distinct weight-two
errors, not separately for each one.

\newpage

## 3. Syndromes and four missing points

For $h$ independent commuting checks the syndromes of errors in
$\mathcal E$ are the binary $h$-vectors recording anticommutation.
Each joint eigenspace has dimension $512/2^h$, by expanding its
projector as the average over the signed check group. Each error
of syndrome $s$ maps the chosen sector unitarily to the sector
$Q_s$ with those signs reversed. Let $n_s$ be the number of
labels in $\mathcal E$ of syndrome $s$.

For $h=3,4$ put $u=32/2^h$. Write $\ell=\operatorname{Tr}(P(I-Q))$.
For $h=4$ assume $\ell\le1/2$; for $h=3$ assume $\ell=0$. Then
$$
                            n_s\le u .                         \tag{6}
$$
Otherwise take $u+1$ error maps $EW$ with this syndrome. By (5) the sum
of their range projectors dominates half the projector onto their
joint span (its positive eigenvalues come from a principal Gram submatrix). The span has dimension
$13(u+1)$. Tracing against $I-Q_s$ gives
$$
            (u+1)\ell\ge \tfrac12(13(u+1)-16u).
$$
For $u=2$ this would require $3\ell\ge7/2$, and for $u=4$
it would require $5\ell\ge1/2$. Both contradict the respective assumptions.

**Parity.** For any $h$, the syndrome multiset has first and
second moments zero over the binary field:
$$
                 \sum_s n_s s=0,\qquad
                 \sum_s n_s ss^{\mathsf T}=0.                 \tag{7}
$$
Indeed each qubit supplies a triple $a,b,a+b$ for $X,Z,Y$ and
contributes $ab^{\mathsf T}+ba^{\mathsf T}$ to the second sum.
Its $(i,j)$ entry records local anticommutation of checks $i,j$;
the checks commute globally. For $h\ge3$ the whole binary cube
also has both moments zero by counting coordinates and pairs.

No four **distinct** points have both moments zero. If their sum
vanishes, translate them to $0,a,b,a+b$ for independent $a,b$.
Translation preserves the second moment in this case and
$ab^{\mathsf T}+ba^{\mathsf T}\ne0$ by independence. Consequently
the deficits $u-n_s$ under (6), which sum to $32-28=4$, consist
of two pairs, possibly coincident. Indeed the number of odd
multiplicities is even, and cannot be two by the first moment
or four by the second. Also, with five independent commuting
checks all 28 syndromes cannot be distinct: their complement
would consist of four forbidden points.

\newpage

## 4. The paired syndromes force a sign inequality

For Theorem 1 suppose $\ell\le1/2$ and take $h=4$.
Every nonidentity element of the signed group has weight in
$\{6,7,8\}$. Its expectation on $P$ in absolute trace is at least
$13-2\ell\ge12$, whereas (4) gives $a_F\le52$ for every other
positive weight.

By §3 all occupied syndromes occur twice, including zero.
There is therefore exactly one single-site error $Z_*$ of zero
syndrome. The other two axes on that site form another pair.
Each of the remaining twelve pairs is on two distinct sites
away from the distinguished site, because the three syndromes
at any other site are nonzero and distinct. Multiply the two
errors in each of these pairs to obtain twelve distinct
weight-two Paulis $A$. Each commutes with the checks and $Z_*$.

Split $Q$ by $Z_*$ into $Q_+,Q_-$ of rank 16 each. Denote
restrictions of $A$ by $A_\pm$. Each has eigenvalues $+1,-1$
with multiplicity eight: its trace on either sector vanishes
by the check expansion since neither $A$ nor $AZ_*$ is in the
check group up to phase. The same argument for $Z_*$ gives
the ranks of the sectors.

**Sign inequality.** For every linear map $X:Q_+\to Q_-$
(using projectors also to denote their ranges),
$$
            \sum_A\operatorname{Tr}(X^* A_- X A_+)
                            \ge -8\|X\|_{\rm HS}^2 .           \tag{8}
$$
To prove this, expand $X$ in maps $Q_- F Q_+$ for Pauli labels
$F$. They span by projecting the full operator basis. Nonzero
maps require $F$ to commute with the four checks and anticommute
with $Z_*$. Each such map is an eigenvector of the self-adjoint
operator $X\mapsto\sum_A A_- X A_+$ with eigenvalue
$\sum_A\chi_A(F)$.

The number of plus signs is even. In the product of the twelve
$A$'s all three axes occur once on each of the eight other
sites, so the product is scalar. If there were **no** plus signs,
$F$ would split every one of the twelve pairs as an additional
check. It would split both pairs from identity and the
distinguished site as well, because each of their products
is $Z_*$ up to phase. The additional check is independent since
it anticommutes with $Z_*$. This would give 28 distinct
five-bit syndromes, impossible by §3. At least two plus signs
give the lower bound $2-10=-8$ on all eigenvalues.

\newpage

## 5. Allowing leakage

Let $U=Q_+W$, $V=Q_-W$. Detection of $Z_*$ gives
$$
 U^*U=pI-L_+,\quad V^*V=qI-L_-,\qquad
 p=(1+c_{Z_*})/2,\quad q=1-p.
$$
Indeed $Q_\pm=Q(I\pm Z_*)/2$. The omitted parts $L_\pm$ are
positive semidefinite with traces $\ell_\pm$ summing to $\ell$.
Set $z=p-q,\ e=\ell_+-\ell_-$. Then
$$
 \|VU^*\|_{\rm HS}^2\le 13pq-q\ell_+-p\ell_-+\ell_+\ell_- ,
$$
by expanding the trace and using $L_-\le\ell_- I$.

For each of the twelve $A$, put $T=U^* A_+ U,\ S=V^* A_- V$.
Since $A$ preserves both sectors, $S+T=c_A I-D$ with
$D=W^*(I-Q)A(I-Q)W$ of trace norm at most $\ell$ by
Hilbert–Schmidt Cauchy–Schwarz. Hence
$$
                   \operatorname{Tr}((S+T)^2)
              \le13 c_A^2+2\ell |c_A|+\ell^2.
$$

On the other hand,
$$
        \operatorname{Tr}(T^2)\ge 10p^2-2p\ell_+,\qquad
        \operatorname{Tr}(S^2)\ge 10q^2-2q\ell_- .
$$
For the first bound write $U=J\sqrt{pI-L_+}$, extending the
polar factor to an isometry. Then $C=J^* A_+ J$ is a Hermitian
contraction with at least five eigenvectors of each sign $\pm1$,
by intersecting a 13-space and each 8-space in dimension 16.
Expand $\operatorname{Tr}(C(pI-L_+)C(pI-L_+))$. The linear
loss is $2p\operatorname{Tr}(C^2 L_+)\le2p\ell_+$ and the last
term is the squared Hilbert–Schmidt norm of $\sqrt{L_+}C\sqrt{L_+}$.
The second bound follows identically.

Now $\sum_A\operatorname{Tr}(ST)\ge-8\|VU^*\|_{\rm HS}^2$
by (8). Summing the lower bounds for
$\operatorname{Tr}(S^2+T^2+2ST)$ gives at least
$$
 120(p^2+q^2)-24(p\ell_++q\ell_-)
 -16(13pq-q\ell_+-p\ell_-+\ell_+\ell_-).
$$
Compare with the upper bound using $\sum_A c_A^2\le2/31$ from
(4) and Cauchy–Schwarz. Substituting $p,q,\ell_\pm$ gives
$$
 8+112 z^2\le4\ell+20ze-4e^2+16\ell^2+
                           2\ell\sqrt{24/31}+26/31 .
$$
But $20ze\le112z^2+4e^2$, and at $\ell\le1/2$ the remaining
right side is at most $6+\sqrt{24/31}+26/31<8$.
This proves (1).

\newpage

## 6. Three checks: local patterns

For exact containment with $h=3$, (6)–(7) give two pairs of
missing syndrome occurrences, now possibly both at one label.
Write their labels as a two-digit string $M$, identifying
$\mathbb F_2^3$ with $0,\ldots,7$ by binary digits, addition by XOR.
Thus $n_s=4-2\,\mathrm{mult}_M(s)$.

Since $n_0$ is two or four, there is either a whole site of
zero syndrome (write $R=0$), or one or three sites with triples
$(0,j,j)$ (list their nonzero $j$'s in $R$ with repetitions).
The remaining $b$ sites have triples on Fano lines, i.e., triples
of distinct nonzero labels summing to zero. The line
multiplicities are uniquely determined. Let $d_j$ be the
remaining occurrences of $j\ne0$ after removing the listed sites.
Then the multiplicity of a line $L$ is
$$
                   \left(\sum_{j\in L} d_j-b\right)/2 ,
$$
since every other line meets $L$ once.

Here are all patterns up to permuting sites, permuting the
three local axes and changing the check basis by
$\mathrm{GL}(3,2)$. Entries in the last two columns record the
certificate weight sum and minimum in §7. A dash makes **no**
existence assertion.

$$
\begin{array}{c|cc|rr@{\qquad}c|cc|rr}
 \text{id}&M&R&W_0&\mu&\text{id}&M&R&W_0&\mu\\ \hline
 0&11&0&-&-&7&12&345&-&-\\
 1&12&0&65&13&8&12&347&-&-\\
 2&11&246&-&-&9&12&447&1449&1365\\
 3&11&247&-&-&10&12&456&-&-\\
 4&12&146&65&13&11&01&1&-&-\\
 5&12&147&65&13&12&01&2&1881&325\\
 6&12&344&69&65&&&&&
\end{array}
$$

For reproducibility, here is a complete enumeration rule also
implemented in the verifier. Take multisets of six or eight lines
from the seven. Append triples $(0,j,j)$ with $0\le j\le7$ in
nondecreasing order of $j$ to obtain nine sites. Count all their
entries together with identity's zero; require even counts at
most four. Sort each triple, then the list of triples, taking
the lexicographic minimum over all 168 permutations of the
nonzero labels preserving XOR. The resulting set equals the set
obtained by expanding the 13 rows above by the line formula.
These are necessary combinatorial possibilities, with further
restrictions to follow.

\newpage

## 7. Integer witnesses and robust exclusion

For each of the six rows with numbers, form the ordered list
of sites by putting the $R$ sites first and then the lines in
lexicographic order. At each site the sorted triple gives the
syndromes of $X,Z,Y$, respectively. This specifies the checks
modulo signs: for each syndrome bit the local check has binary
$X,Z$ exponents equal to that bit of the $Z,X$ syndromes, in
that order. All local permutations of axes are achievable up to
signs by single-qubit unitaries. Actual check signs will not
matter.

Let $H$ be the eight check labels, $C$ their Pauli centralizer.
Products of labels ignore phases. Use the positive integer
weights $w_E$ in **submission/weights.json** (unlisted labels
have weight zero), supported on $E\in C$ of weight at most two.
The exact verification is
$$
 W_0=\sum_E w_E,\qquad
 \min_{F\in C}\left\{
      13\sum_E w_E\chi_E(F)-64\sum_{g\in H} w_{Fg}
               \right\}=\mu>0.                              \tag{9}
$$
The verifier runs through all $4^9$ phase-free labels per row,
testing all $32768$ elements of $C$; (9) uses only integer sums.
No symmetry reduction of the test or numerical solver is required.
For exact containment, $a_F=0$ off $C$ and $a_{Eg}=a_E$. Thus
(9) already contradicts (3) upon multiplication by $a_F$ and
summation. The details with leakage are as follows.

Put $x=1-\operatorname{Tr}(PQ)/13$ for a chosen sector.
Then $\sum_{F\notin C} a_F\le 2x\cdot512K$. Indeed averaging
$gPg$ over the group removes precisely the off-centralizer
coefficients and preserves the diagonal sector blocks. The
squared Hilbert–Schmidt norm retained is at least
$\operatorname{Tr}((QPQ)^2)\ge K(1-x)^2$ by rank and trace.
Moreover for active $E$, $a_{Eg}\ge a_E-4K^2 x$. Choose the
sign of $g$ to be positive on $Q$. Since $E$ commutes with
$g$, its trace against $P$ changes by at most $2Kx$ upon
multiplication by $g$, and both traces have modulus at most $K$.

Multiply the expression in braces by $a_F$ and sum over **all**
$F$. Outside $C$ the subtraction is zero, so dividing by $512K$
gives a lower bound $\mu(1-2x)-26W_0x$. By (3) the same
normalized sum equals
$$
 \frac1K\sum_E w_E\left(a_E-\frac18\sum_{g\in H}a_{Eg}\right)
                        \le 52W_0 x .
$$
Thus $x\ge\mu/(2\mu+78W_0)>1/454$ in all six rows. This proves
Theorem 2: only 0, 2, 3, 7, 8, 10 and 11 remain for exact
containment.

\newpage

## 8. Separation from the known construction

Take the nine-cycle graph basis consisting of $Z$-translates of
its graph state. In the numbering of [2, Eq. (2)], the projector
$Q_0$ selects the words
$$
\begin{array}{rrrrrr}
 \emptyset&267&459&2368&3589&23456789\\
 147&1246&1579&1234678&1345789&1235689.
\end{array}
$$
Digits denote sets of sites, added by symmetric difference.
Any error $E\in\mathcal E$ permutes words up to phase by a shift
$h_E$: zero for identity, $\{i\}$ for $Z_i$, the two neighbors
of $i$ for $X_i$, and the sum of these for $Y_i$, by the graph
stabilizers. The 336 shifts of these twelve words by single
errors including identity are all distinct. Thus
$D_0=\sum_E E Q_0 E$ is a rank-336 projector.

On a word $y$ outside the twelve, the entry of the diagonal operator
$\sum_E E D_0 E$ counts ordered triples $(E,F,w)$ with
$y=w+h_F+h_E$ and $w$ one of the twelve. Direct tally gives
$$
 \begin{array}{c|rrrrr}
  \text{entry}&12&16&20&24&28\\\hline
  \text{frequency}&16&240&216&16&12
 \end{array}
$$

This can be reproduced by the three loops just described. Choose
a unit vector $\psi\in P$ perpendicular to $Q_0$, possible by
dimension. The preceding count implies
$\sum_E\langle E\psi,D_0 E\psi\rangle\ge12$.

Let $T$ project onto the span of the 28 vectors $E\psi$.
Their frame operator differs from $T$ by a traceless operator
supported there of Hilbert–Schmidt norm at most $4/\sqrt{85}$
by (5), since the nonzero spectrum of the frame operator is that of $G$. Pair this
difference with $TD_0T-T/2$, of norm at most $\sqrt{28}/2$
in the same norm. It follows that
$$
                   \operatorname{Tr}(T D_0)\ge12-4\sqrt{7/85}.
$$
For a pure code $G=I$, so the loss is zero.

Set $R=P-|\psi\rangle\langle\psi|$. Then $T$ is orthogonal to
every $ERE$ by detection. Hence
$$
 \operatorname{Tr}(T D_0)\le \sum_E
       \operatorname{Tr}((I-ERE) E Q_0 E)
       =28(12-\operatorname{Tr}(PQ_0)).
$$
This proves (2). The bound applies to the best rank-12
subprojection since $R$ already retains the full overlap with
$Q_0$.

\newpage

## 9. Reproduction and limits

Sections 2–5 require no enumeration or numerical assumptions.
Section 6 uses only seven possible Fano lines and permutations
on seven symbols. For §7 the complete finite proof data consist
of the weight file and (9); the check can be written as:

~~~text
for each certificate row:
    expand the nine sites as in Sections 6 and 7
    generate the eight Pauli labels of H
    for F in {I,X,Y,Z}^9 commuting with every g in H:
        total = sum over E of 13 w[E] times the commutation sign of E,F
        total -= 64 times the sum over g in H of w[Fg]
        require total > 0
~~~

The commutation sign is negative if and only if there are an
odd number of sites with distinct nonidentity labels. The
search for small multipliers used numerical linear programming
on orbits, but no feasibility assertion is inferred for the seven
remaining patterns. The exact test requires neither correctness
of the search nor a particular choice of orbit representatives.

The last tally in §8 is a separate check of a specific known
code. It rules out continuous approaches to that code with
arbitrarily small overlap loss, including rotations of its
physical bases, without assuming a graph description of $P$.
It is not a classification of codes of dimension twelve.

See the repository guide for commands, exact outputs and
negative controls. In particular, none of these computations
amounts to testing an explicit rank-13 candidate.

## References

1. Q. Qian, [Physics Commons PC-90298, proposal #2883](https://github.com/OpenRSI-Foundation/physics-commons/issues/2883), especially the polynomial in “Best known result” and the [calibration suite](https://github.com/QingyunQian/OpenProblemHunter/blob/557423a80cca2b86f4279f4dc23a2f07e9f89365/proposals/nine-qubit-distance-three-optimal-dimension/verify.py).
2. S. Yu, Q. Chen, C. H. Lai and C. H. Oh, [Nonadditive quantum error-correcting code](https://arxiv.org/pdf/0704.2122v1), Eq. (2).
3. A. Rigby, J. C. Olivier and P. Jarvis, [Heuristic construction of codeword stabilized codes](https://arxiv.org/pdf/1907.04537v2), §III.B and Table III.
4. G. Anglès Munné and F. Huber, [SDP bounds on quantum codes: rational certificates](https://arxiv.org/pdf/2603.19901v1), §§3 and 4, especially Table 1.
