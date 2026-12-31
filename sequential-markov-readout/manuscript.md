# When Can a Quantum Signal Be Measured Immediately?

**Exact sequential readout of binary Markov sources with a mixed final qubit**

Research manuscript · Version 2.1 · 30 December 2026

## Abstract

We characterize when measuring each emission on arrival attains the collective minimum error for the final label of a binary Markov chain. The earlier emissions are distinct nonorthogonal pure pairs. The final pair consists of arbitrary qubit states. For a noncommuting pair, two zeros of a conditional determinant delimit the region in which a signed decomposition into pure states is possible. Inside this closed interval a backward change of path weights reduces the decision to a pure source. After the last independent reset, equality requires and suffices for symmetry of every transformed transition. Outside the interval only fixed decisions can give equality on a nontrivial suffix. A support argument handles singular endpoints. Commuting outputs admit a separate compatibility test. The tests take linear arithmetic work in the number of rounds. We give a three-round reversal of the raw symmetry test, a two-copy corollary and examples of how small the ideal gain can be.

## 1. Why the last signal matters

Consider a receiver that can either measure a pulse now or preserve it until later pulses arrive. Classical storage and adaptive control are free. Can the receiver improve its final guess by keeping quantum information across rounds? We study the decision at one specified final time. A strict gap for the complete stream rules out every immediate-measurement policy. It need not identify a particular pulse that must be stored.

For a static pure binary hypothesis, adaptive local measurements can attain the joint optimum [1,2]. A changing label produces a mixture of paths even when each emission is pure. Quantum belief propagation [3,4] and coherent recovery of error masks [6] address related tasks with different resources or labels. We ask for equality with a classical transcript of unrestricted length. Local discrimination of orthogonal subspaces [5] enters because an optimum need only distinguish the two signs of a weighted difference.

The main result is a test on transition probabilities (Section 2). The proof first treats pure signals and a single measurement cut (Sections 3–4). It then rules out additional equality cases at singular points (Section 5) and constructs the equivalent pure decision (Section 6). The distinction between equality for one loss and recovery of an entire statistical experiment is essential. The transformation preserves the signed score of every binary decision up to scale. It need not preserve even the outcome distribution of one measurement.

### 1.1. Relation to estimation and local discrimination

The operator used in Section 4 is the binary specialization of Personick's Bayesian least-squares estimator [18,19]. Its relation to binary estimation on classical–quantum channels is also studied in [20]. The fidelity measurement is due to Fuchs and Caves [8], with the structure of optimal refinements discussed in [9]. Our use of these results is to decide when a single classical record retains the best terminal decision after another signal arrives. Appendix A compares this requirement with the upper Fuchs–van de Graaf equality condition [21]. Section 4.2 separates the decision from local Fisher information and state recovery [22].

A cut can also be viewed as one-way discrimination between the positive and negative spectral subspaces of a decision operator [5,23]. Appendix B spells out the reduction. The Markov problem adds a constraint at every earlier time. Its content lies in eliminating the search over measurements in favor of the backward test and proving that equality propagates through the actual sequential tree. The matrix equation alone is an established estimation result.

## 2. Experiment and main result

Let $X_j\in\{+,-\}$ for $1\le j\le n$, with $0<q=\Pr(X_1=+)<1$. For $j\ge2$ write

$$
a_j=\Pr(+\mid +),\quad b_j=\Pr(+\mid -),\quad
g_j=a_j-b_j,\quad \delta_j=a_j+b_j-1.
$$

The first argument is the new state. All transition entries are strictly positive. A reset has $g_j=0$. A symmetric transition has $\delta_j=0$. Conditioned on a path, the output is a product of known states. Before the last round the emissions are pure pairs with overlaps $s_j=|\langle\psi_{j,+}|\psi_{j,-}\rangle|\in(0,1)$. There is no receiver backaction on the source. A basis in each such span gives the projectors

$$
\rho_{j,\pm}=(I+s_j Z\pm t_j X)/2,\qquad t_j=\sqrt{1-s_j^2},
$$

where $X,Z$ are Pauli matrices. Equal costs are assigned to the two errors in guessing $X_n$. The collective receiver can measure all outputs jointly. The sequential receiver can use any POVM on the current output, conditioned on all previous classical outcomes, with no persistent quantum system. Both know the model. Denote their optimal probabilities by $P_J$ and $P_L$.

Write $K_j$ for the row-stochastic transition matrix with first column $(a_j,b_j)^\top$. If a reset occurs, delete the observations before the last reset and start at its arrival label with prior $a_j$. The discarded history is independent of the remaining experiment. It supplies at most an independent ancilla or randomization. Renumber the suffix from 1. A single remaining emission always gives equality.

### 2.1. Noncommuting final states

For a suffix of length at least two choose the final Bloch axes along the difference and the perpendicular component of the mean. With $b$ unindexed, write
$$
\rho_\pm=\tfrac12[I+(b\pm h)X+cZ],\qquad h,c>0,\quad (b\pm h)^2+c^2\le1.
$$
Let $x=2a_n-1,\ y=2b_n-1$. For a predicted bias $z$, twice the conditional Helstrom difference is
$$
L(z)=(1+z)\rho_+-(1-z)\rho_-=zI+(h+bz)X+czZ.
$$
Its determinant vanishes at
$$
l=-h/(\sqrt{1-c^2}+b),\qquad u=h/(\sqrt{1-c^2}-b).
$$
Here $-1\le l<0<u\le1$. Define on $[l,u]$
$$
w(z)=\frac{(u+l)z-2ul}{u-l},\qquad f(z)=z/w(z).
$$

**Theorem 1 (backward test).** After the reduction above, apply the following rules in order.

1. If $\min(x,y)\ge u$ or $\max(x,y)\le l$, a constant guess is optimal.
2. If either bias is outside $[l,u]$ and rule 1 fails, then $P_J>P_L$.
3. Otherwise replace the first column of $K_n$ by $((1+f(x))/2,(1+f(y))/2)^\top$. Starting with $w_{n-1}=(w(x),w(y))^\top$, compute for $j=n-1,\ldots,2$
$$
w_{j-1}=K_j w_j,\qquad K'_j(i,d)=K_j(i,d)w_j(d)/w_{j-1}(i).
$$
Equality holds exactly when **every** transformed first column, including the last, sums to one. In that case a single retained sign and a known schedule suffice.

For two rounds rule 3 reduces to
$$
h(x+y)+2bxy=0. \qquad (1)
$$
Indeed $w$ is positive and affine, and $xw(y)+yw(x)=0$ gives (1). For equal purity $b=0$, the interval test remains necessary. For two pure final states $l=-1,u=1$, so all weights are one. Each backward step uses a fixed number of arithmetic operations. This complexity statement does not include the precision required to decide an exact equality from uncertain data.

### 2.2. A three-round reversal

Take $q=1/2$, $s_1=s_2=0.8$ and $(h,b,c)=(0.3,0.1,0.6)$. The last biases $(1/5,-3/17)$ satisfy (1). The ratio $w(x)/w(y)=17/15$ changes an earlier transition probability $p$ into $17p/(15+2p)$.

| Original first column of $K_2$ | Transformed first column | Optimal scores |
|:--|:--|:--|
| $(4/5,1/5)$ | $(68/83,17/77)$ | $P_J>P_L$ |
| $(60/77,15/83)$ | $(4/5,1/5)$ | $P_J=P_L$ |

The two experiments have identical final physics and identical last transitions. The physically symmetric earlier transition loses equality. The asymmetric one attains it. The inequalities follow from exact fractions, independently of the small numerical gap in Section 9.

## 3. The pure source

**Proposition 2 (terminal suffix).** Suppose all pairs are pure with overlaps in $(0,1)$. In the original indexing let $k$ be the last reset index, or 1 if there is none. Then

$$
P_J=P_L\quad\Longleftrightarrow\quad
\delta_j=0\ \text{for every } k<j\le n.
$$

In the equality case let $q_k=q$ if $k=1$ and $q_k=a_k$ otherwise. Put $h_k^2=1-4q_k(1-q_k)s_k^2$. The nonnegative recursion

$$
h_j^2=1-s_j^2+g_j^2s_j^2h_{j-1}^2,\qquad
P_J=P_L=(1+h_n)/2
$$

requires only one retained sign in addition to the known schedule. The theorem concerns any finite number of rounds. It does not give a uniform lower bound on a strict gap.

A reset factors the averaged history from all later data, including the newly emitted pulse. An independent ancilla cannot improve a POVM optimum, and a sequential receiver may discard the old transcript. We therefore work on the suffix starting at $k$.

For the current label let $A,B$ be its two subnormalized history states, with $\operatorname{Tr}(A+B)=1$. Set $u=2\|\sqrt A\sqrt B\|_1$. A measurement gives masses $w_i=\operatorname{Tr}E_i(A+B)$ and signed posterior biases $z_i=\operatorname{Tr}E_i(A-B)/w_i$. Ignore zero weights. The root fidelity measurement formula [8,9], scaled by homogeneity, gives

$$
u=\min_{\{E_i\}}\sum_i w_i\sqrt{1-z_i^2}.
$$

A symmetric transition keeps $w_i$ fixed and sends $z_i$ to $g z_i$. The map $x\mapsto\sqrt{1-g^2+g^2x^2}$ is convex and nondecreasing on the positive half-line. Applying Jensen's inequality before minimizing gives $u_{\mathrm{pred}}\ge\sqrt{1-g^2+g^2u^2}$. Appending the pure pair multiplies this quantity by $s$. Initially $u_k=2s_k\sqrt{q_k(1-q_k)}$. Thus $u_j^2\ge1-h_j^2$. For a Helstrom measurement the average of $|z_i|$ equals $\|A-B\|_1$. The average of unit vectors $(|z_i|,\sqrt{1-z_i^2})$ has length at most one. Hence $\|A-B\|_1^2+u^2\le1$, giving the claimed collective upper bound.

To attain it let $v$ be the predicted signed bias, initially $2q_k-1$ and subsequently $g$ times the previous signed posterior bias. Measure

$$
(tX+vsZ)/\ell,\quad \ell=\sqrt{t^2+v^2s^2}.
$$

For outcome $e=\pm1$ the probability is $(1+ev/\ell)/2$ and the unnormalized posterior difference is $(v+e\ell)/2$. The posterior bias is exactly $e\ell$. Its magnitude is fixed in advance, so the previous sign is sufficient. This proves the forward construction. It also explains why simply counting possible classical histories overstates the memory requirement.

## 4. A single cut with an arbitrary quantum prefix

Suppose the entire prefix may be measured jointly, but only its classical result may survive until the final pulse. Let the prefix states weighted by the **predicted final label** be $(S+T)/2,(S-T)/2$, with $\operatorname{Tr}S=1$ and $S\pm T>0$ on the prefix support. Let $0<s<1$ be the last overlap and $t=\sqrt{1-s^2}$. Define

$$
\Delta=\tfrac12[T\otimes(I+sZ)+S\otimes tX],\qquad C=tS+i sT.
$$

**Lemma 3 (cut formula and equality).** Let $R$ be the unique Hermitian solution of $SR+RS=2T$. Then

$$
P_J=\tfrac12(1+\|\Delta\|_1),\qquad
P_{\mathrm{cut}}=\tfrac12(1+\|C\|_1),\qquad
P_J=P_{\mathrm{cut}}\ \Longleftrightarrow\ [S,R^2]=0.
$$

In all cases $P_L\le P_{\mathrm{cut}}$. With a one-pulse prefix $P_L=P_{\mathrm{cut}}$.

**Proof of the value.** The joint formula is Helstrom's [7]. For prefix effect $E_i$ the conditional difference on the last signal has trace norm $|\operatorname{Tr}(E_i C)|$, by the two eigenvalues and $|\operatorname{Tr}E_iT|\le\operatorname{Tr}E_iS$. Choose phases to align all terms. The phased sum of effects is a contraction, since it is the compression of a diagonal unitary by the isometry with components $\sqrt{E_i}$. Trace duality bounds the sum by $\|C\|_1$. A maximizing unitary from polar decomposition has spectral projections giving a POVM reaching the bound. This also applies to mixed prefix states.

**Necessity.** The difference $\Delta$ is invertible. It is congruent to the direct sum of $(S+T)/2$ and $-(S-T)/2$ via the two linearly independent final vectors as columns. The optimal binary effects are uniquely the sign projections of $H=\operatorname{sign}\Delta$. Refine an optimal prefix measurement into rank-one rays. For each ray $u$, the positive and negative contributions to the final decision are supported in the respective sign spaces, as their sums are the corresponding projections. Together their ranges span $u\otimes\mathbb C^2$. Consequently the sign operator preserves this fiber, acting on it as

$$
H(z)=\frac{tX+szZ}{\sqrt{t^2+s^2z^2}},\qquad
z=\frac{\langle u|T|u\rangle}{\langle u|S|u\rangle}.
$$

Fibers with unequal z have orthogonal prefix rays. Indeed Hermiticity implies $\langle u|v\rangle[H(z_u)-H(z_v)]=0$. Group the rays by z and choose an orthonormal basis in each span. In the resulting basis H is controlled by values $z_i$.

For any indices let $M=T_{ij}(I+sZ)+tS_{ij}X$. Commutation with $\Delta$ yields $H(z_i)M=MH(z_j)$. Equal values give $T_{ij}=z_i S_{ij}$. For unequal values the X and Z coefficients force $T_{ij}=0$. If also $S_{ij}\ne0$, conjugation by X gives $z_i=-z_j$. Thus the diagonal operator with entries $z_i$ solves the Sylvester equation, and its square commutes with S. Uniqueness follows from $S>0$. In particular, **the original optimal prefix outcomes, grouped by the sign of z, measure the sign of T**, with freedom on the zero block. Indeed T has no cross terms between distinct groups and its diagonal blocks are z times positive compressions of S.

**Sufficiency.** Diagonalize R. The equation gives $T_{ij}=(z_i+z_j)S_{ij}/2$, and commutation of $R^2$ with S permits nonzero entries of S only for equal or opposite eigenvalues. Thus the controlled $H(z_i)$ commutes with $\Delta$ by the same block identities. It squares to identity. Vary s continuously from zero to its specified value, holding S and T fixed. At zero $H\Delta=S\otimes I/2>0$. Both factors stay invertible, and the product remains Hermitian, so positivity persists. The controlled observable therefore realizes the optimal sign. This proves the criterion.

For general outcomes the same argument applies almost everywhere by refining the density of the POVM with respect to its trace measure. Alternatively, finite optimal sequential strategies exist by backward induction. At each step the continuation value is continuous in the scalar posterior by the supremum of uniformly Lipschitz affine fixed-strategy scores. Multiplication by the outcome probability extends it continuously at zero mass. Refining to pure rays cannot lower the value. Compactness of the convex hull of ray projectors paired with their continuation rewards gives a finite maximizing mixture with the prescribed mean projector.

### 4.1. Necessity for a pure chain

**Lemma 4 (two rounds).** For a pure first pair of overlap $r\in(0,1)$, put $A=q\rho_+$, $B=(1-q)\rho_-$, $S=A+B$, $D=A-B$. The predicted difference is $T=gD+\delta S$. The two receivers tie exactly for $g=0$ or $\delta=0$.

To see this write $S=(I+w\cdot\sigma)/2$ and $D=(z_0I+u\cdot\sigma)/2$ in Pauli coordinates, where $z_0=2q-1$. Purity gives $w\cdot u=z_0$ by taking the trace of $SD$. Thus $R=\delta I+g u\cdot\sigma$ solves the equation in Lemma 3. Its square commutes with S precisely if $\delta g=0$, since $[S,D]\ne0$ for the assumed pair. This proof avoids parameter optimization over first measurements.

**Completion of Proposition 2.** Work after the last reset. If a sequential strategy reaches the joint optimum, then every positive-probability history up to the last two pulses must allow the conditional two-pulse collective optimum. Otherwise keeping that history and changing just its last two measurements gives a better admissible collective strategy. The conditional prior on the penultimate state is interior by positive transitions, or by the initial assumption. Lemma 4 forces the last transition to be symmetric since it is not a reset.

Now regard all the measurements before the final pulse as a single prefix POVM. It attains the cut optimum and the joint optimum. The sign-grouping statement of Lemma 3 applies also to this particular POVM after rank-one refinement. Such refinement can be done sequentially by retaining the extra outcomes and using the old conditional settings. Here $T=gD$ with $D$ the weighted difference for the penultimate label. The sign measurement of T is therefore, up to relabeling, optimal for D. The prefix itself admits a sequential strategy attaining its collective optimum. Repeating the argument removes one round at a time. All required prefix states S have full support on the tensor product of the signal spans, because all paths have positive weights and their product vectors form a basis. This completes necessity.

Orthogonal outputs can reveal a state perfectly and identical outputs can be discarded. At deterministic transitions invertibility can fail. These endpoints are excluded from the converse. For two rounds with a strict gap, a two-dimensional coherent memory is sufficient by isometric compression of the first span and necessary because dimension one allows only a classical transcript. This counts ideal dimension, not the cost of synthesizing the compression or the final measurement.

### 4.2. What an optimal record need not retain

**One local Fisher information.** Put $\tau=\operatorname{Tr}T$ and consider the normalized family $S_\theta=S+\theta(T-\tau S)$ near zero. The symmetric logarithmic derivative at zero is $R-\tau I$ because its Jordan product with $S$ equals the tangent. The quantum Fisher information there is $\operatorname{Tr}(SR^2)-\tau^2$. Measuring $R$ attains it for every such pair. Indeed, an outcome in eigenvalue $r$ has log-likelihood derivative $r-\tau$ at zero. This remains true when $[S,R^2]\ne0$ and Lemma 3 rules out equality. Preserving that scalar local information therefore cannot certify the terminal decision. Gao et al. [22, Proposition 1.1] separately show that even preservation of SLD information throughout a family need not imply recoverability.

**Example 1 (loss under a change of prior).** Set $S=\operatorname{diag}(0.9,0.1)$ and $T=0.18X$. The states $S\pm T$ have trace one and positive determinant. For equal priors $R=0.36X$, so $R^2$ is scalar. The $X$ measurement attains the joint terminal score with any pure last pair as in Lemma 3. Could its record also regenerate both prefix states? Change the prior for $S+T$ to 0.7. The weighted difference becomes $0.4S+T$. Its trace norm before measurement and the norm of the classical difference after measurement are
$$
\sqrt{0.32^2+0.36^2}=0.48166378\ldots,\qquad
|0.2+0.18|+|0.2-0.18|=0.4.
$$
A channel recovering both states from the same record would have to increase this norm. Contractivity excludes every such channel, including a Petz recovery map. The changed prior is a witness against recovery. The original equal-prior terminal score remains intact.

## 5. Necessity for a mixed final pair

We prove the two-round obstruction first. Let $A,B$ be the two first projectors multiplied by their positive priors. Set $S=A+B$, $T=xA+yB$ and
$$
D=A\otimes L(x)+B\otimes L(y)=T\otimes(I+bX+cZ)+hS\otimes X.
$$
The actual weighted difference is $D/2$, hence $P_J=1/2+\|D\|_1/4$ [7]. As $x\ne y$ after reset removal, $S>0$ and $[S,T]\ne0$. With the two prior-scaled signal vectors as columns (square roots of the priors), congruence identifies the inertia of $D$ with that of $L(x)\oplus L(y)$. This proves the constant-decision rule.

**Lemma 5 (compression at a singular optimum).** For any finite-dimensional prefix, suppose a rank-one prefix POVM with effects $|v_i\rangle\langle v_i|$ followed by a last measurement reaches the joint optimum. Write $D_{ij}=\langle v_i|D|v_j\rangle$ for blocks on the last system. For any Hermitian sign $H_i$ of $D_{ii}$ extended by arbitrary signs on its kernel,
$$
H_iD_{ij}=\langle v_i|\,|D|\,|v_j\rangle=D_{ij}H_j. \qquad (2)
$$

**Proof.** Write $D=D_+-D_-$ for its positive and negative parts. The sum of the compressed trace norms is at most $\operatorname{Tr}|D|$. Equality forces equality term by term. The two positive compressions then have orthogonal supports, since an optimal binary effect must be identity on one and zero on the other. For a positive block matrix, the range of an off-diagonal block lies in the support of the corresponding diagonal block, by Cauchy–Schwarz. Apply this on both sides to each part separately. This proves (2) without requiring a unique global sign. The finite refinement argument in Section 4 applies here as well.

### 5.1. Constant and nonconstant decisions

Put $z_i=T_{ii}/S_{ii}$. For $z_i\ge u$ or $z_i\le l$ take respectively $I$ or $-I$, including equality. In the open interval take
$$
H(z_i)=\frac{(h+bz_i)X+cz_iZ}{\sqrt{(h+bz_i)^2+c^2z_i^2}}.
$$
A constant and an interior outcome have zero cross block. Otherwise (2) forces a nonzero block to have rank one with a row or column along an eigenline of the interior axis. It is complex symmetric. If $S_{ij}=0$ the block is zero or invertible because $b^2+c^2<1$. Otherwise its determinant forces $T_{ij}/S_{ij}=l$ or $u$. But the corresponding endpoint axis cannot share that eigenline. The determinant of the two axis vectors at distinct biases $z,z'$ is $hc(z'-z)$. Opposite constant signs also force a zero block.

A zero block implies both scalar entries $S_{ij},T_{ij}$ vanish. Thus the positive constant, negative constant and interior groups are mutually orthogonal in the $S$ inner product. In dimension two, two nonempty groups would have to lie on two lines. Completeness of the effects makes those lines orthogonal in the ordinary inner product too, since two weighted unit projectors summing to identity form an orthonormal basis. This would diagonalize both $S,T$. A single constant group forces semidefiniteness by equality of the compressed and joint norms. It remains to analyze exclusively interior outcomes.

### 5.2. Grouping the rays and bounding the biases

For different biases, the $X,Z$ coefficients of (2) give $T_{ij}(H_i-H_j)=0$ and thus $T_{ij}=0$. For equal biases the commutator gives $T_{ij}=z_iS_{ij}$. Let $E_z$ sum all effects of bias $z$. Completeness gives
$$
TE_z=E_zT=E_zTE_z=zE_zSE_z.
$$
For $z\ne0$ the last expression has the full range of $E_z$, and $E_z$ acts as identity on that range. Thus these effects are projections. The zero group is their orthogonal complement. One group would imply $T=zS$. In two dimensions we therefore have two orthogonal lines, with $T$ diagonal and $S_{12}\ne0$.

Equation (2) gives $H(z_1)X=XH(z_2)$. Reflection of the axes implies $h(z_1+z_2)+2bz_1z_2=0$. Compare the coefficients of $\det(T-\lambda S)=\det S(x-\lambda)(y-\lambda)$. They give
$$
S_{11}S_{22}(z_1+z_2,z_1z_2)=\det S\,(x+y,xy),
$$
which proves (1).

To see why (1) alone is insufficient, let $H$ be the controlled sign on these two lines, and $D_0$ the block diagonal part of $D$. Equation (2) implies $HD=|D|$ in the grouped basis. Since both compressed biases are interior, $HD_0>0$. Thus $H[(1-t)D_0+tD]>0$ for $0\le t<1$. In this interpolation $T$ stays fixed and $S_t$ scales the off-diagonal entries of $S$ by $t$. The eigenvalues of $S_t^{-1/2}TS_t^{-1/2}$ move continuously from the interior biases to $x,y$. Crossing either endpoint before $t=1$ would make the interpolated operator singular, by congruence to two $L$ blocks. Thus $x,y\in[l,u]$. This proves necessity even if the endpoint operator has a kernel.

### 5.3. Two failures of the pure-output test

Take equal initial probabilities and first overlap 0.8. In the first signal basis $S=\operatorname{diag}(0.9,0.1)$ and $T=\delta S+0.3gX$, where $g=(x-y)/2$ and $\delta=(x+y)/2$. The Sylvester solution is $R=\delta I+0.6gX$. Set $b=0$, $h=0.3$, $c=0.8$ on the last signal. Its interval is $[-0.5,0.5]$. The following cases differ only in their transition probabilities.

**Example 2 (commutation is insufficient).** For $(g,\delta)=(0.6,0)$ the prefix is exactly that of Example 1. Yet $x=0.6$ and $y=-0.6$ lie on opposite sides of the interval. To check the separation independently of the backward test, the block of $\Delta=D/2$ from odd to even parity, ordered as $(01,10)$ and $(00,11)$ respectively, is
$$
\frac14\begin{pmatrix}0.54&0.648\\0.072&0.06\end{pmatrix}.
$$
The diagonal parity blocks vanish. The displayed block is invertible and its orthogonal polar factor has rows $(2,3)/\sqrt{13}$ and $(3,-2)/\sqrt{13}$. Thus
$$
\operatorname{sign}\Delta=(2Z\otimes X+3X\otimes I)/\sqrt{13}.
$$
The prefix coefficients fail to commute, so Appendix B gives strict separation despite $[S,R^2]=0$. Numerical evaluation gives $P_J=0.71633308$ and $P_L$ approximately $0.70793269$, a gap of about 0.840 percentage points.

**Example 3 (commutation is unnecessary).** For $(g,\delta)=(0.1,0.7)$ the two biases are 0.8 and 0.6. Both exceed 0.5, so the difference is positive and always guessing plus achieves $(1+\delta)/2=0.85$. Yet $R^2$ contains a nonzero $X$ term and fails to commute with $S$. The distinction arises because the conditional optimum can become a fixed decision. Appendix C gives the exact single-cut formula where that branch is absent.

## 6. The backward transformation and completion of Theorem 1

Define
$$
P_+=L(u)/(2u),\quad P_-=L(l)/(2l),\quad
A_z=\frac{u(z-l)}{u-l},\quad B_z=\frac{-l(u-z)}{u-l}.
$$
The endpoint matrices have trace one and rank one after scaling. The axis determinant in Section 5 shows that the two pure states are distinct and nonorthogonal. Affine interpolation yields
$$
L(z)/2=A_zP_+-B_zP_-,\qquad A_z+B_z=w(z),\quad A_z-B_z=z.
$$
For $z\in[l,u]$ both coefficients are nonnegative. The two normalized factors are $(1\pm f(z))/2$. The construction uses signed differences, unlike a reverse test preparing a statistical family [17].

Let $\pi$ be the row prior on the reduced suffix, $C=\pi w_1$ and $\pi'_i=\pi_iw_1(i)/C$. Use the transitions of Theorem 1 and the endpoint final projectors. For each path ending at the penultimate state $i$, cancellation of successive weights makes its new prefix probability the old probability times $w_{n-1}(i)/C$. Inserting the interpolation proves the operator identity
$$
\Delta=C\Delta',\qquad P=1/2+C(P'-1/2). \qquad (3)
$$
Here $\Delta$ is the actual difference of the two subnormalized terminal hypotheses. The second identity follows for each fixed decision effect $E$ by writing the score as $1/2+\operatorname{Tr}[(2E-I)\Delta]/2$. It survives separate optimization over either receiver class. The prior and transition change is a calculation on the score, with no physical purification step.

An optimal sequential strategy that ties must attain conditional joint optimality on the last two emissions after any history of positive mass. Otherwise a collective receiver can improve that branch. The earlier transition positivity leaves an interior conditional prior. Section 5 therefore excludes rule 2 and forces (1) in rule 3. For longer suffixes rule 1 still follows by summing same-sign path contributions. Within rule 3, positive weights preserve nonreset transitions because the earlier kernels undergo invertible diagonal scalings and $f$ is strictly increasing. If the transformed last transition is interior, Proposition 2 applied to (3) completes both directions.

**Deterministic endpoint.** Under (1), if one transformed bias has magnitude one, the other is its negative. Sufficiency follows directly from Section 3 with $g_n=\pm1$. For necessity use Lemma 5 on the transformed pure final pair with $b=0,h=t_n,c=s_n$ in its own Bloch frame. Choose the nonconstant axis even at $z_i=\pm1$, which is allowed on the kernel. The grouping argument through $TE_z=zE_zSE_z$ used no dimension bound and still applies. Grouping by sign gives the optimal measurement of $T$, now equal up to sign to the penultimate difference. Refining the original sequential tree locally and retaining its old controls realizes this grouping by classical processing. The prefix therefore attains equality and Proposition 2 applies to its interior transitions. This proves Theorem 1, including the closed endpoints.

## 7. Commuting outputs

**Proposition 6.** In a common eigenbasis let $p_{m,\pm}$ be the two conditional probabilities of outcome $m$. Define
$$
d_m(z)=((1+z)p_{m,+}-(1-z)p_{m,-})/2.
$$
Keep only rows $(d_m(x),d_m(y))$ with strictly opposite signs. With no rows equality holds. With two nonproportional retained rows there is strict separation. Otherwise take one retained row, use its absolute entries as weights at round $n-1$ in Section 2 and test symmetry of the reweighted pure prefix alone.

**Proof.** For penultimate weighted histories $A,B$, the joint difference is block diagonal with blocks $d_m(x)A+d_m(y)B$. Each discarded row admits a constant decision. Proportional rows use the same measurement with possible outcome reversal. One retained row gives exactly the reweighted prefix decision by the cancellation in Section 6. For two independent retained rows fix any positive-mass history up to round $n-2$. The remaining penultimate projectors have positive priors and do not commute. Each block has a unique nontrivial optimal projection because its coefficients have opposite signs. The commutator of the blocks equals the determinant of the coefficient rows times the commutator of the weighted projectors. Hence their sharp binary measurements are incompatible. A shared earlier record could only give postprocessings of a common POVM [16]. A joint receiver can improve this conditional decision by reading $m$ first. This establishes necessity.

## 8. A corollary for two identical copies

Conlon et al. [14,15] analyzed the equal-purity setting, including equality at equal priors and advantages for biased priors. We give the full-rank unequal-purity formula as a corollary. Here a single label selects two identical copies, a different preparation from the changing source.

**Corollary 7.** For full-rank noncommuting qubits $\rho_\pm$, let $k_1<k_2$ be the eigenvalues of $\rho_-^{-1/2}\rho_+\rho_-^{-1/2}$ and $t=q/(1-q)$. Equality holds exactly for
$$
t\le k_2^{-2},\qquad\text{or}\quad t\ge k_1^{-2},\qquad\text{or}\quad
q=q_*=\frac{\det\rho_-}{\det\rho_++\det\rho_-}.
$$

**Proof.** On the first copy set $S=q\rho_++(1-q)\rho_-$ and $T=q\rho_+-(1-q)\rho_-$. Sandwich the two spectral projections of $S^{-1/2}TS^{-1/2}$ by $S^{1/2}$. They give rank-one weights summing to $S$, nonorthogonal because $[S,T]\ne0$. Their coefficients in $T$ are the generalized eigenvalues $z_i=(tk_i-1)/(tk_i+1)$, obtained by solving $\det(T-zS)=0$. Thus the two-round difference has the form of Section 5 with biases $z_1,z_2$. The last determinant gives $l=(1-k_2)/(1+k_2)$ and $u=(1-k_1)/(1+k_1)$. The two fixed regions follow by comparison. Simultaneous membership in the closed interval requires $t=1/(k_1k_2)$, when the biases equal the opposite endpoints and balance automatically. Taking determinants gives the result.

For $(h,b,c)=(0.3,0.1,0.6)$ the determinants are $0.12,0.15$. The nonconstant equality prior is $5/9$. At $q=1/2$ joint and sequential success are approximately 0.686446 and 0.683238. At $q=0.62$ the gap is approximately 0.581 percentage points. The balanced prior equates the weighted probabilities of the antisymmetric outcome, since that probability on two copies is $\det\rho$. That single outcome need not implement the full decision.

Appendix D gives an independent proof. In the strict regions it excludes even separable binary measurements, a stronger conclusion specific to this two-copy experiment.

## 9. Numerical checks and the cost of delay

We checked 75 symmetric pure chains against explicit path matrices and 120 instances of (3) for lengths two through six. The largest absolute bias discrepancy was below $4\times10^{-16}$ and the largest Frobenius residual below $2\times10^{-16}$, respectively. The supplement also includes 20 two-copy checks and eight three-round examples.

For independent checks of two-round predictions, we optimized the original decision without the backward substitution. In the real bases used here the first effect can be replaced by its real part without changing the conditional difference. The resulting Bloch disk has a convex reward (a trace norm after an affine map). A distribution of Bloch vectors describes a POVM when its mass is one and its mean vanishes. Maximizing the average reward on an inscribed polygon gives a lower estimate. An affine dual majorant, shifted upward by its maximum positive violation at the vertices of a circumscribed polygon, gives an upper estimate by convexity. For three rounds the same procedure allows a joint measurement on the two remaining signals and thus upper-bounds sequential performance.

Among 36 fixed and 360 targeted random two-round rows, all 178 predicted separations had positive numerical lower estimates. The other 218 were consistent with equality to solver accuracy. For the first row of Section 2.2 the joint score was 0.655228485 and the relaxed sequential upper estimate was 0.655227502. These are floating-point checks with repeated parameter choices, not interval certificates or estimates of how often a gap occurs in nature.

### 9.1. Storage can erase the ideal gain

Consider two pure pairs with uniform prior, $r=s=0.8$, $g=0.6$ and varying $\delta$. Here $r$ denotes the earlier overlap and $t=\sqrt{1-s^2}$. Lemma 3 gives the clean sequential benchmark.

For a coherent first pair passing through vacuum pure loss of power transmission $\eta$, replace r by $r^\eta$ only in the joint arm. The relevant net score is $P_J(r^\eta,s)-P_L(r,s)$. It is nondecreasing by channel composition. For a strict interior gap the score at zero transmission is negative: a first measurement that changes the posterior gives a strict gain over ignoring it by convexity of $\sqrt{t^2+s^2z^2}$ and $g\ne0$. Analyticity on the interior then gives a unique crossing. For independent heralded erasure of the stored first pulse, let $P_0$ be the last-only score. With no preliminary extraction of information the threshold is $(P_L-P_0)/(P_J-P_0)$. This does not optimize over weak measurements before storage.

**Storage thresholds for two pulses.** Gains are percentage points (pp). Thresholds specify equality with the clean sequential receiver.

| Asymmetry | Ideal gain (pp) | Power threshold | Erasure survival |
|---:|---:|---:|---:|
| 0.02 | 0.001714 | 99.9306% | 99.9477% |
| 0.05 | 0.010674 | 99.5671% | 99.6738% |
| 0.20 | 0.160020 | 93.2597% | 95.0129% |
| 0.30 | 0.332061 | 85.3307% | 89.3750% |

### 9.2. Noise in the first signal

For common input noise compare optimal receivers on the same ensemble. For extra memory noise compare the joint receiver with a clean sequential arm. Set $\delta=0.2$ and retain the parameters above. A common first-qubit depolarizing channel of strength 0.05 reduces the gap to 0.13009 pp. Putting this channel only in storage instead yields a net loss of 0.16594 pp. Damping off-diagonal entries by a factor 0.95 in the symmetric signal basis only during storage yields a loss of 0.14304 pp. These calculations hold the last signal pure.

For a field model we displace a thermal state with mean occupation m by opposite real amplitudes $\pm\sqrt{-\log(r)/2}$. Its initial number weights are proportional to $[m/(1+m)]^j$. We exponentiate the truncated displacement generator in dimensions 18 and 26. Over the grid in the supplement the two cutoffs change the reported probabilities by less than $10^{-12}$. This is a convergence diagnostic, not a rigorous truncation bound. At $m=0.1$ the common-input gap is 0.13915 pp. At the same m with **symmetric** transitions it is 0.05372 pp: the joint score is 0.826766 and the sequential score 0.826229. Both are below the clean symmetric score 0.832770. A relative advantage can arise while absolute performance declines. The pure-state hypothesis in Proposition 2 matters.

### 9.3. Microwave feasibility screen

The Google Willow error-correction specification reports a mean relaxation time of 68 microseconds and a cycle of 1.1 microseconds [10,11]. A cycle containing gates and resets is not a free-relaxation interval. For a scale comparison only, consider a two-state idle process with excited state labeled plus,

$$
g=\exp(-\tau/T_1),\qquad \delta=(2p_\infty-1)(1-g).
$$

Assume $p_\infty=0.01$, uniform preparation and both overlaps 0.8. These are hypothetical inputs. For a wait of 1.1 microseconds, the ideal gain is 0.02002 pp, requiring extra first-arm transmission above 99.6547%. At 10 microseconds the gain is 0.18919 pp and the threshold is 95.9095%. Waiting also changes the state being predicted. This calculation cannot justify lengthening a correction cycle.

Wenner et al. [12] distinguish 99.41% absorption, 97.4% receiver efficiency and 95.5% storage efficiency for shaped microwave pulses. None establishes end-to-end transmission for the assumed delay. Even a hypothetical 99.41% first-arm transmission misses the short-wait threshold. Connolly et al. [13] observe unequal upward and downward rates in a different device and drive-induced transitions outside the computational subspace. Rate asymmetry is experimentally plausible, while the binary product-emission approximation requires validation. No joint set of public parameters examined here establishes device-level gain.

A useful first experiment randomizes blinded pulse pairs across symmetric, biased and reset transition tables. Record the preparation labels separately from the receiver, retain failed attempts and independently characterize the two conditional signal states and first-arm transfer. Compare joint performance with the most favorable sequential score over a calibration confidence region. The symmetric pure and reset controls should show no excess. A discrepancy there warrants testing preparation leakage, mixed inputs and receiver calibration. Testing logical recovery requires an additional downstream experiment.

## 10. Discussion

A final measurement can change which earlier distinctions matter to a decision. The backward weights quantify this dependence using only the terminal pair and the source transitions. In the noncommuting case the signal overlaps of the earlier pure pairs affect the size of the gap but drop out of the equality test within their open domain. This explains how the same classification can accompany widely different engineering margins.

The proof uses a classical binary trajectory, conditional product emissions, known parameters, equal error costs and no receiver backaction. It does not cover general intermediate mixed states, multi-label recovery or logical error rates. Lemma 3 handles a mixed prefix at one cut with a pure final signal. That relaxation does not certify that a sequence of local operations implements the prefix measurement. A positive gap also gives no lower bound on the gate count of a useful module beyond excluding a purely classical inter-round record.

**Data and code.** The companion archive contains the source, deterministic scripts, numerical tables and run instructions. All examples are calculations. No device data were collected. The archived two-round comparison intervals are ancillary to the analytic proofs.

## Appendix A. What the cut criterion preserves

Under Lemma 3 set $A=(S+T)/2$, $B=(S-T)/2$. The condition $[S,R^2]=0$ is equivalent to the existence of one prefix measurement minimizing both the squared error for the predicted sign and the measured Bhattacharyya coefficient of $A,B$. This is a compatibility interpretation for two specified objectives.

For estimates $d_i$ and effects $E_i$, completion of the square using the Sylvester equation gives the risk
$$
1-\operatorname{Tr}(SR^2)+\sum_i\operatorname{Tr}[S(d_i I-R)E_i(d_i I-R)].
$$
As $S>0$, every optimal effect is supported on an eigenspace of $R$. Let $N>0$ solve $NAN=B$, uniquely obtained by taking the positive square root of $A^{1/2}BA^{1/2}$ and sandwiching by $A^{-1/2}$. Cauchy–Schwarz gives
$$
\sqrt{\operatorname{Tr}(AE_i)\operatorname{Tr}(BE_i)}
\ge\operatorname{Re}\operatorname{Tr}(AE_iN).
$$
Summing gives the root fidelity [8,9], attained by measuring $N$. Equality requires each effect to be supported on an eigenspace of $N$, by proportionality of $E_i^{1/2}A^{1/2}$ and $E_i^{1/2}NA^{1/2}$. On a simultaneous optimal effect with $R$ value $r$, the likelihood ratio fixes the $N$ value to $\sqrt{(1-r)/(1+r)}$. Completeness therefore gives $N=[(I-R)(I+R)^{-1}]^{1/2}$. Conversely this relation supplies a common measurement.

In the eigenbasis of $R$, write $a=r_i$, $b=r_j$. Both have modulus below one since $S\pm T>0$. For $S_{ij}\ne0$, substitution in $NAN=B$ gives
$$
\sqrt{\frac{(1-a)(1-b)}{(1+a)(1+b)}}=\frac{2-a-b}{2+a+b}.
$$
Squaring and clearing positive denominators reduces to $(a+b)(a-b)^2=0$. Thus precisely equal or opposite eigenvalues can be coupled, as required. This interpretation does not imply reversibility of a measurement channel.

### A.1. Comparison with the upper fidelity bound

Take normalized $\rho=S+T$ and $\sigma=S-T$, which requires $\operatorname{Tr}T=0$. Write $D_{\mathrm{tr}}=\|\rho-\sigma\|_1/2$ and $F=\|\sqrt{\rho}\sqrt{\sigma}\|_1$. Theorem 2, Eq. (25) of Liu et al. [21] characterizes $D_{\mathrm{tr}}^2+F^2=1$ for invertible states. Apart from identical states, their positive $N$ solving $N\rho N=\sigma$ has a reciprocal two-point spectrum and commutes with $\rho-\sigma$.

If $R^2=r^2I$ with $0<r<1$, the preceding formula for $N$ gives the reciprocal pair $\sqrt{(1-r)/(1+r)}$ and its inverse. Both signs occur by $\operatorname{Tr}(SR)=0$. The Sylvester equation kills the cross terms of $T$ between the two signs. Thus $[N,T]=0$. Conversely, in the two eigenspaces of such an $N$, the relation $N\rho N=\sigma$ gives $T_{ij}/S_{ij}=(1-n_i n_j)/(1+n_i n_j)$ whenever $S_{ij}\ne0$, with $n_i$ the eigenvalues of $N$. This vanishes for opposite blocks and takes opposite constant values within the blocks, recovering $R^2=r^2I$ by uniqueness.

The cut condition permits several magnitudes. For $S=I_4/4$ and $T=\operatorname{diag}(0.2,-0.2,0.8,-0.8)/4$, all matrices commute, so the cut is lossless. But $D_{\mathrm{tr}}=0.5$ and $F=(\sqrt{0.96}+0.6)/2$, giving $D_{\mathrm{tr}}^2+F^2\approx0.87394$. Global saturation is strictly stronger in this normalized setting.

## Appendix B. A finite-dimensional test at a single cut

Let $\Delta$ be any invertible weighted difference on a finite prefix and a finite last system. Expand $H=\operatorname{sign}\Delta=\sum_j H_j\otimes B_j$ in a real basis of Hermitian last-system operators. The prefix may be measured jointly before the last signal without loss **if and only if** all Hermitian $H_j$ commute pairwise. This is a specialization of one-way subspace discrimination [5,23]. It does not assert that the prefix measurement itself is sequential.

**Proof.** Commuting coefficients share an eigenbasis. Measuring that basis selects a last-system block of the involution $H$ and its sign decision. Conversely, invertibility fixes both optimal effects uniquely. For a rank-one prefix refinement, the two contributions from each ray are dominated by the corresponding sign projections. Their ranges together span the ray tensored with the last space. That space is therefore invariant under $H$. Taking a matrix element between the ray and any perpendicular vector and using independence of the $B_j$ shows that the ray is a common eigenvector of every $H_j$. The rays span the prefix, so every commutator vanishes. Positive rescaling of $\Delta$ has no effect.

For singular $\Delta$, assigning the kernel one arbitrary sign can exclude an optimal measurement. Instead one can ask whether a complete rank-one POVM exists for which the compressions of $\Delta_+$ and $\Delta_-$ have orthogonal supports for every outcome. Necessity follows from Lemma 5. Sufficiency follows by deciding between those supports conditionally and summing the recovered norms. This version may still require a POVM search.

## Appendix C. Equal-purity mixed outputs with an arbitrary prefix

Retain $S,T$ from Section 4 and set $\rho_\pm=(I+cZ\pm hX)/2$ with $c,h>0$ and $c^2+h^2\le1$. Let $\kappa=h/\sqrt{1-c^2}$ and $W=S^{-1/2}TS^{-1/2}$. For prefix effects $E_i$ define $p_i=\operatorname{Tr}(E_iS)$ and $z_i=\operatorname{Tr}(E_iT)/p_i$, ignoring zero weights. The two eigenvalues of $L(z_i)$ give the success with optimal conditional decisions,
$$
\frac12+\frac12\sum_i p_i\max\{|z_i|,\sqrt{h^2+c^2z_i^2}\}.
$$
If $\|W\|_\infty<\kappa$ then
$$
P_{\mathrm{cut}}=\tfrac12(1+\|hS+i cT\|_1),\qquad
P_J=P_{\mathrm{cut}}\quad\Longleftrightarrow\quad [S,R^2]=0 .
$$

**Proof by scaling.** Set $T'=T/\kappa$. The norm assumption gives $S\pm T'>0$. With pure last signals of overlap $c$, the difference in Lemma 3 becomes
$$
\Delta'=\tfrac12[T'\otimes(I+cZ)+\sqrt{1-c^2}\,S\otimes X]=\Delta/\kappa .
$$
Every binary score above one half scales by $\kappa$ on returning to the original experiment. Lemma 3 yields the norm formula, and the transformed Sylvester solution is $R/\kappa$, preserving the commutator test. Examples 2 and 3 show why one cannot drop the spectral restriction indiscriminately. This argument is for an arbitrary prefix at a single cut. Theorem 1 treats the closed endpoints under its Markov assumptions.

## Appendix D. Independent proof of Corollary 7

Let $\Delta=q\rho_+^{\otimes 2}-(1-q)\rho_-^{\otimes 2}$. Congruence by $(\rho_-^{-1/2})^{\otimes 2}$ and positive rescaling give inertia determined by
$$
tk_1^2-1,\quad tk_1k_2-1,\quad tk_1k_2-1,\quad tk_2^2-1 .
$$
The two outer regions, including their boundaries, are semidefinite. At $t=1/(k_1k_2)$ only one positive and one negative eigenline remain. The two orthogonal eigenvectors can be perfectly distinguished by a first-copy measurement and a conditional second-copy measurement [24]. Their behavior on the kernel does not affect the optimum.

Elsewhere between the fixed regions the inertia is one against three with no kernel. The unique optimal binary measurement has a rank-one effect. If the measurement were separable, that effect would project onto a product vector, since every positive product term must have its range on the same line. The line is swap invariant by uniqueness. An antisymmetric vector cannot be a product, and a symmetric product has the form $v\otimes v$ up to a scalar.

Suppose this product is an eigenvector with eigenvalue $\lambda\ne0$. Put $a=\rho_+v$, $b=\rho_-v$. In coefficient-matrix form the eigenvector equation is
$$
qaa^{\mathsf T}-(1-q)bb^{\mathsf T}=\lambda vv^{\mathsf T},
$$
where the transpose has no conjugation. If $a,b$ are independent the determinant on the left is $-q(1-q)\det[a\ b]^2\ne0$, impossible. If dependent they must both lie along $v$ since the right side is nonzero and both states are invertible. Two Hermitian qubit matrices sharing an eigenvector commute, also impossible. Compactness of the finite-dimensional separable effect pairs makes the gap strict even for the best separable measurement. This last strengthening does not extend by this proof to general Markov emissions.

## References

[1] A. Acín et al. Multiple copy 2-state discrimination with individual measurements. [arXiv:quant-ph/0410097](https://arxiv.org/abs/quant-ph/0410097).

[2] S. Brandsen et al. Adaptive procedures for discrimination between arbitrary tensor-product quantum states. [arXiv:1912.05087](https://arxiv.org/abs/1912.05087).

[3] C. Piveteau and J. M. Renes. Quantum message-passing algorithm for optimal and efficient decoding. [arXiv:2109.08170](https://arxiv.org/abs/2109.08170).

[4] C. Piveteau and J. M. Renes. Efficient and optimal quantum state discrimination via quantum belief propagation. [arXiv:2509.19441](https://arxiv.org/abs/2509.19441).

[5] J. Walgate and L. Hardy. Nonlocality, asymmetry, and distinguishing bipartite states. [arXiv:quant-ph/0202034](https://arxiv.org/abs/quant-ph/0202034).

[6] S. Savadatti et al. Certified separation between coherent and adaptive temporal processing of quantum-error-correction readout. [arXiv:2611.25216](https://arxiv.org/abs/2611.25216).

[7] C. W. Helstrom. Quantum Detection and Estimation Theory. Academic Press, 1976.

[8] C. A. Fuchs and C. M. Caves. Mathematical techniques for quantum communication theory. Open Systems & Information Dynamics 3, 345–356 (1995).

[9] D. Chen and H. Zhu. Optimal quantum measurements with respect to the fidelity. [arXiv:2511.22487](https://arxiv.org/abs/2511.22487).

[10] Google Quantum AI. [Willow Spec Sheet](https://quantumai.google/site-assets/downloads/willow-spec-sheet.pdf), Chip 1, December 2024.

[11] Google Quantum AI and Collaborators. Quantum error correction below the surface code threshold. [arXiv:2408.13687](https://arxiv.org/abs/2408.13687).

[12] J. Wenner et al. Catching time-reversed microwave photons with 99.4% absorption efficiency. [arXiv:1311.1180](https://arxiv.org/abs/1311.1180).

[13] T. Connolly et al. Full characterization of measurement-induced transitions of a superconducting qubit. [arXiv:2506.05306](https://arxiv.org/abs/2506.05306).

[14] L. O. Conlon et al. Discriminating mixed qubit states with collective measurements. [arXiv:2302.08882](https://arxiv.org/abs/2302.08882).

[15] L. Conlon et al. Attainability of quantum state discrimination bounds with collective measurements on finite copies. [arXiv:2408.06678](https://arxiv.org/abs/2408.06678).

[16] C. Carmeli, T. Heinosaari and A. Toigo. State discrimination with post-measurement information and incompatibility of quantum measurements. [arXiv:1804.09693](https://arxiv.org/abs/1804.09693).

[17] K. Matsumoto. A new quantum version of f-divergence. [arXiv:1311.4722](https://arxiv.org/abs/1311.4722).

[18] S. D. Personick. Application of quantum estimation theory to analog communication over quantum channels. IEEE Transactions on Information Theory 17 (1971). [DOI 10.1109/TIT.1971.1054643](https://doi.org/10.1109/TIT.1971.1054643).

[19] M. Tsang. Generalized conditional expectations for quantum retrodiction and smoothing. Eq. (4.15). [arXiv:1912.02711](https://arxiv.org/abs/1912.02711).

[20] A. Mandal and H. D. Pfister. Reed-Muller codes on CQ channels via a new correlation bound for quantum observables. [arXiv:2502.03785](https://arxiv.org/abs/2502.03785).

[21] M. L. Liu, F. Kanitschar, A. Arqand and E. Y.-Z. Tan. Lipschitz continuity of quantum-classical conditional entropies with respect to angular distance and related properties. [arXiv:2210.04874](https://arxiv.org/abs/2210.04874).

[22] L. Gao, H. Li, I. Marvian and C. Rouzé. Sufficient statistic and recoverability via quantum Fisher information metrics. [arXiv:2302.02341](https://arxiv.org/abs/2302.02341).

[23] T. Singal. Framework for distinguishability of orthogonal bipartite states by one-way local operations and classical communication. [arXiv:1509.08450](https://arxiv.org/abs/1509.08450).

[24] J. Walgate, A. J. Short, L. Hardy and V. Vedral. Local distinguishability of multipartite orthogonal quantum states. [arXiv:quant-ph/0007098](https://arxiv.org/abs/quant-ph/0007098).
