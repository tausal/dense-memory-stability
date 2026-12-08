# Overlap Moments Do Not Determine Fixed-Point Stability in Cubic Dense Associative Memory

For the cubic energy and strict one-spin stability of a uniformly chosen
stored memory, the leading load threshold is $N^2/(6\log N)$ for iid fair
spins and $N^2/(20\log N)$ for a randomly placed forced block of
$\lfloor N^{3/4}\rfloor$ spins. The same proof gives the leading
threshold $N^{p-1}/(2C_p\log N)$ for every odd $p\ge3$, where $C_p$
is a Gaussian moment of order $2(p-1)$, equal to $(2p-3)!!$ for iid
spins (Theorem 3′); even $p$ needs a different argument.

The two parts are built as a contrast. Part 1 shows that without
coordinate exchangeability, matching $M_4$ or $M_6$ fails at the
polynomial scale: a law with a fixed forced block has an
energy-lowering flip at a typical target with probability at least
$1/6-o(1)$ already at $P=\lfloor N^{3/2}\rfloor$, while a moment-matched
mixture with a rare, randomly placed half-block type is stable
throughout $P=o(N^2/\log N)$. Part 2 shows that even
after coordinate alignment is removed, matching $M_4$ or $M_6$ still
fails at the leading constant: two exchangeable laws with equal moment
have different limiting stability at $P\sim N^2/(30\log N)$, and the
order reverses at $P\sim N^2/(10\log N)$, because a mixture splits by
target type. No law in either part has an atom of polynomial mass:
every individual pattern has probability at most $2^{-N/2}$ for large $N$, and the
laws in Part 2 are moreover built from pattern types of nonvanishing
probability. Antipodal collisions, which need such an atom, are
treated separately in Proposition A.1. The cubic model isolates the effect:
its normalized flip variance has a fourth-order leading term, and the
relevant fourth moment depends on the target type.

Independent per-pattern site permutations serve as a diagnostic
decomposition of correlated-pattern capacity loss, not as a retrieval
mechanism. The fixed block of Part 1 carries two effects: shared site
alignment, because every pattern is forced on the same sites, and a
macroscopic empirical magnetization $\sum_iu_i\approx N^{3/4}$. A
coordinate-exchangeable law on $\{\pm1\}^N$ is determined by the law of
its magnetization, so independent shuffling removes the first effect
and keeps exactly the second. Alignment therefore accounts for the loss
of stability already at $P=\lfloor N^{3/2}\rfloor$, and the surviving
magnetization accounts for the drop of the leading prefactor from $1/6$
to $1/20$. Fixed points of the shuffled ensemble are measured in its
own coordinates.

## Relation to prior work

McEliece et al. distinguish most-pattern and all-pattern exact recovery
in the classical model. Krotov and Hopfield give the
finite-difference update for polynomial energies and, from a
single-site signal-to-noise calculation, assert the iid benchmark for
that exact energy-flip rule: a stored pattern is a fixed point with
high probability at $P=N^{p-1}/(c_p\log N)$ for $c_p>2(2p-3)!!$.
[McEliece et al. (1987)](https://ntrs.nasa.gov/citations/19870065520) ·
[Krotov and Hopfield (2016), §2](https://proceedings.neurips.cc/paper_files/paper/2016/file/eaae339c4d89fc102edd9dbdb6a28915-Paper.pdf)

Demircigil, Heusel, Löwe, Upgang and Vermet reproduce the
Krotov–Hopfield assertion as their Theorem 1.1 and do not prove it.
Their rigorous result is for the related induced-field update
$\hat T$, built from the polynomial local field of the tensor
$W=N^{-(p-1)}\sum_\mu(\xi^\mu)^{\otimes p}$: their Theorem 1.2, part
(2), proved in their Section 2, gives the same sufficient condition
$c_p>2(2p-3)!!$ for that update. At $p=3$ the benchmark prefactor is
$1/6$. For iid spins and the exact cubic flip rule, Theorem 3 below
proves the Krotov–Hopfield benchmark with this sharp prefactor, on
both sides: stability for $c>6$ and, when $P\sim N^2/(c\log N)$ with
$c<6$, a strictly energy-lowering flip at a typical target with
probability tending to one. Theorem 3′ extends both sides to every
odd $p\ge3$. The sharp thresholds for mixed target types are new in
full: the constant $C(z)$, and for the shuffled block law stability
for $c>20$ and instability for $c<20$.
[Demircigil et al. (2017), Theorems 1.1–1.2 and §2](https://arxiv.org/pdf/1702.01929)

Löwe studies Markov-correlated patterns in the classical model.
De Marzo and Iannelli analyze spatially correlated Ising patterns in
dense associative memory using the induced local field and a
signal-to-noise calculation based on ensemble moments of the
target-aligned local field. Their criterion asks “whether its
expectation is positive and larger than its standard deviation.”
This motivates asking whether a single ensemble-average overlap
moment could serve as a universal stability criterion. Theorem 1
and Corollary 5 test that stronger criterion for the exact cubic
energy. Theorem 2 gives sufficient bounds based on the conditional
or ensemble fourth moment.
[Löwe (1998)](https://doi.org/10.1214/aoap/1028903378) ·
[De Marzo and Iannelli (2023), Eqs. (12)–(13) and Appendix B](https://arxiv.org/pdf/2207.05218)

## Part 1. Limits of ensemble moments

Typical-target stability concerns a uniformly chosen stored target
and the probability that all its one-spin flip costs are positive.
Whole-codebook stability requires positive costs at every stored
target. Throughout, the stored patterns are iid draws from a
globally sign-symmetric law on $\{\pm1\}^N$, represented as iid
snapshots times independent fair global signs. The tensor projection
identity applies to every binary pattern law.

**Theorem 1 (limits of a scalar overlap moment).** For each
$r\in\{4,6\}$ separately, there are two such pattern laws with the
same $M_r$ at each sufficiently large $N$, each giving every
individual pattern probability at most $2^{-N/2}$. At
$P=\lfloor N^{3/2}\rfloor$, a typical target under the first law is
strictly stable with probability tending to one. Under the second law
it has an energy-lowering flip with probability at least $1/6-o(1)$.

**Proof.** Write
$Q(u,v)=u\cdot v/N$ and let $T_6=\mathbb E[\xi^{\otimes 6}]$ for a single
pattern draw. For independent draws,

$$
M_6=\mathbb E[Q(\xi,\xi')^6]=N^{-6}\|T_6\|_F^2.
$$

### Rare-type mixture

Let $h=\lfloor N/2\rfloor$. A *rare snapshot* sets a uniformly random
set of $h$ sites to $+1$ and draws the other $N-h$ spins independently
and fairly. The mixture draws a fair-spin snapshot with probability
$1-\varepsilon_N$ and a rare snapshot with probability
$\varepsilon_N$, then applies an independent fair global sign. Every
individual pattern has probability at most $2^{-\lceil N/2\rceil}$, so
the law has no atom of polynomial mass. Let $R_n$ denote a sum of $n$
independent fair signs and write $\mu_{N,r}=\mathbb E[(R_N/N)^r]$
for the iid fair-spin overlap moment. In particular,
$\mu_{N,6}=15N^{-3}-30N^{-4}+16N^{-5}$.
A pair has the ordinary random-overlap law whenever at least one draw is
from the fair-spin component, because a fair snapshot multiplied
sitewise by an independent snapshot is again fair. For two rare
snapshots, let $H$ be the size of the intersection of their forced
sets. Sites in the intersection contribute $+1$ and all other sites
contribute independent fair signs, so the unsigned overlap is
$H+R_{N-H}$ in law, with $H$ hypergeometric. Write
$\rho_{N,r}=\mathbb E[((H+R_{N-H})/N)^r]$ for two rare snapshots.
Since $H/N\to1/4$ in probability and
$\mathbb E[(R_{N-H}/N)^2\mid H]\le1/N$, the normalized overlap tends
to $1/4$ in probability. It is bounded by one, so
$\rho_{N,6}\to4^{-6}$. Thus

$$
M_6=\mu_{N,6}+\varepsilon_N^2(\rho_{N,6}-\mu_{N,6}).
$$

For a fixed fair-spin target $t$, the conditional sixth moment over its
competitor is
$(1-\varepsilon_N)\mu_{N,6}+\varepsilon_N\,\mathbb E[Q(t,u)^6\mid t]$ for
a rare competitor $u$. Given $t$, the overlap $t\cdot u$ is the sum of
$t$ over a uniform $h$-subset plus an independent $R_{N-h}$. Its
conditional mean is $(h/N)\sum_it_i$, and Hoeffding's bound for
sampling without replacement controls the fluctuation, so
$\mathbb E[Q(t,u)^6\mid t]=O_{\Pr}(N^{-3})$ over the draw of $t$.
Taking $\varepsilon_N\asymp N^{-3/4}$ inflates $M_6$ by order
$N^{3/2}$ relative to $\mu_{N,6}$, while the conditional moment divided by
$\mu_{N,6}$ tends to one in probability.

### Conditional cubic stability bound

Fix the unsigned snapshots $t,u_1,\ldots,u_{P-1}$ and let $g_0,g_1,\ldots$
be their independent fair global signs. Write $\xi^0=g_0t$ and
$\xi^j=g_ju_j$ for $1\le j\le P-1$, and evaluate one-spin flip costs
from $s=\xi^0$. For competitor $j$, put $q_j=t\cdot u_j$ and
$x_{ji}=t_i u_{ji}$. In the cubic energy
$E(s)=-\sum_{j=0}^{P-1}(s\cdot\xi^j)^3$, the target's self
contribution to the flip cost is
$S=N^3-(N-2)^3=6(N-1)^2+2$. Write $w(u)=(6u^2+2)/S$ for the
normalized cubic weight. With the flip cost divided by $S$, the
cost at site $i$ is $1+Z_i$, where

$$
Z_i=\sum_{j=1}^{P-1}(g_0g_j)a_{ji},
\qquad
a_{ji}=x_{ji}w(q_j-x_{ji}),
\qquad
\sigma_i^2=\sum_{j=1}^{P-1}a_{ji}^2.
$$

Conditional on the snapshots and $g_0$, the products $g_0g_j$ are
independent fair signs. The one-sided Rademacher bound, followed by a
union bound over sites, gives

$$
\Pr_g(\exists i\colon 1+Z_i\le 0\mid\text{snapshots})
\le \sum_{i=1}^N\exp[-1/(2\sigma_i^2)].
$$

A site with zero variance contributes zero to the bound. For example,
if $\max_i\sigma_i^2\le c/\log N$ with probability tending to one over
the snapshots for some $c<1/2$, the target is stable with probability
tending to one.

For the mixture, condition on the target being drawn from the fair-spin
component. Every $q_j$ then has the marginal law of $R_N$ over the
snapshots, whatever the type of competitor $j$. Since $|x_{ji}|=1$, for a universal
constant $C$,

$$
\max_i\sigma_i^2\le \frac{C}{N^4}\sum_{j=1}^{P-1}(1+q_j^4).
$$

Using $\mathbb E[R_N^4]=3N^2-2N$ gives an expected upper bound of
$O(P/N^2)$. Markov's inequality makes the variance criterion hold
with probability tending to one whenever $P=o(N^2/\log N)$.
The argument needs only the marginal overlap law over snapshots.
Since $\varepsilon_N\to0$, the uniform stored target is stable with
probability tending to one at these loads. This is a typical-target
statement; whole-codebook stability of the mixture is not claimed.

### Two ensembles with exactly the same sixth moment

Take $k=\lfloor N^{3/4}\rfloor$. In the second ensemble, make the
first $k$ spins of each unsigned snapshot $+1$, draw the other spins
independently and fairly, and apply an independent fair global sign.
Its ensemble sixth moment is
$B_{N,6}=\mathbb E[((k+R_{N-k})/N)^6]\sim N^{-3/2}$.
Indeed, for each positive even $r\le6$,
$\mathbb E[R_{N-k}^r]=O(N^{r/2})$, and expanding the sixth power
gives $k^6(1+o(1))$ in the numerator. Choose the mixture probability

$$
\varepsilon_N=\sqrt{\frac{B_{N,6}-\mu_{N,6}}{\rho_{N,6}-\mu_{N,6}}}\sim 64N^{-3/4},
$$

which lies in $[0,1]$ for all sufficiently large $N$ (exact
computation gives $\varepsilon_N\le1$ from $N=256$). This matches
$M_6$, and hence $\|T_6\|_F$, exactly at each such $N$. The block
ensemble gives every pattern probability at most $2^{-(N-k)}$, so
neither ensemble has an atom of polynomial mass.

Set $P=\lfloor N^{3/2}\rfloor$. The mixture is stable at a typical
target by the variance bound above. In the second ensemble, fix a site
$i$ in the common block. Here $x_{ji}=1$ and $q_j=k+R_{N-k}$ in law.
With probability tending to one, all $q_j\ge k/2$. The probability of
an exception is bounded by $(P-1)\exp[-k^2/(8(N-k))]$ by the
Rademacher tail bound and a union bound. On this event
$a_{ji}\ge c_0 k^2/N^2$ for a constant $c_0>0$, so
$\sigma_i^2\ge (P-1)c_0^2 k^4/N^4\to\infty$.

Conditional on the snapshots, $Z_i$ is symmetric and
$\mathbb E_g[Z_i^4]=3\sigma_i^4-2\sum_j a_{ji}^4\le3\sigma_i^4$.
For $\sigma_i^2>1$, Cauchy–Schwarz gives
$\sigma_i^2\le1+(\mathbb E_g[Z_i^4]\Pr_g(Z_i^2>1))^{1/2}$.
By symmetry,

$$
\Pr_g(Z_i<-1)\ge \tfrac16(1-1/\sigma_i^2)^2.
$$

Thus the typical target in the second ensemble has a strictly
energy-lowering flip with probability at least $1/6-o(1)$.
The two ensembles have the same $N$, load, and sixth tensor norm but
differ on whether typical-target stability holds with probability
tending to one. This rules out a universal criterion based on those
scalars for iid, globally sign-symmetric binary pattern laws.

### Exact fourth-moment match

The squared cubic flip weight has a fourth-order leading term in the
overlap. With the same $k$ and $P$, the fair-spin and block fourth moments
are $\mu_{N,4}=\mathbb E[(R_N/N)^4]\sim 3N^{-2}$ and
$B_{N,4}=\mathbb E[((k+R_{N-k})/N)^4]\sim N^{-1}$.
Since $\rho_{N,4}\to4^{-4}$, the mixture fourth moment is
$\mu_{N,4}+\varepsilon_N^2(\rho_{N,4}-\mu_{N,4})$,
so the separate choice

$$
\varepsilon_N=\sqrt{\frac{B_{N,4}-\mu_{N,4}}{\rho_{N,4}-\mu_{N,4}}}
\sim 16N^{-1/2}
$$

matches $M_4=N^{-4}\|T_4\|_F^2$ exactly for all sufficiently large $N$.
The mixture stability estimate only requires $\varepsilon_N\to 0$ at
this load, and the block ensemble still has a strictly energy-lowering
flip with probability at least $1/6-o(1)$. Thus the same stability
separation holds for a criterion based on the fourth tensor norm alone.

## Part 2. A stability guarantee after independent site shuffling

Independent per-pattern shuffling is the diagnostic described in the
introduction. It removes shared site alignment and keeps each
pattern's magnetization, so the shuffled law is the
coordinate-exchangeable law with the same magnetization distribution.
Stability is evaluated at the shuffled stored patterns. This
comparison makes no retrieval claim for queries in the original site
labels.

### A sufficient condition for a typical target

**Theorem 2 (sufficient stability conditions).** For iid snapshots
with independent fair global signs, let
$m_4(t)=\mathbb E_u[Q(t,u)^4\mid t]$ for an independent competitor
$u$. A typical target is strictly stable with probability tending
to one if

$$
(P-1)\log N\,[N^{-4}+m_4(t)]\xrightarrow{\Pr}0
$$

over the target draw. The deterministic condition
$(P-1)\log N\,(N^{-4}+M_4)\to0$ also suffices.

**Proof.** Even powers are unchanged by the global signs. The bound
on $\max_i\sigma_i^2$ from Part 1 gives

$$
\mathbb E[\max_i\sigma_i^2\mid t]
\le C(P-1)(N^{-4}+m_4(t)).
$$

For any $0<c<1/2$, conditional Markov bounds the
probability of $\max_i\sigma_i^2>c/\log N$ by the smaller of one and
$C(P-1)\log N\,[N^{-4}+m_4(t)]/c$. This bounded quantity tends to zero
in probability and hence in expectation. On the complementary event,
the conditional sign bound gives failure probability at most
$N^{1-1/(2c)}$.

Since $M_4=\mathbb E_t[m_4(t)]$, the deterministic condition
$(P-1)\log N\,(N^{-4}+M_4)\to0$ also suffices by Markov's inequality.

### The tensor projection under shuffling

Write $\bar\xi=\pi\xi$ with $\pi$ an independent uniform permutation of
the sites, sampled separately for every pattern. Set
$T_r=\mathbb E[\xi^{\otimes r}]$. For independent draws and any integer
$r\ge1$, expanding the overlap gives
$M_r=\mathbb E[Q(\xi,\xi')^r]=N^{-r}\|T_r\|_F^2$.
Under global sign symmetry both sides vanish for odd $r$.
The shuffled tensor $\bar T_r$
replaces every entry by its mean over the orbit of that index tuple.
The residual sums to zero on each orbit and is orthogonal to the orbit
mean. Summing `orbitVariance` over orbits therefore gives

$$
M_r-\bar M_r=N^{-r}\|T_r-\bar T_r\|_F^2.
$$

In particular, shuffling contracts the ensemble second and fourth
moments. For a competitor with unsigned overlap numerator $q$, exactly
$(N+q)/2$ sites have $x_{ji}=+1$ and $(N-q)/2$ have $x_{ji}=-1$, so
`cubicWeightPolynomial` gives
$\sum_i a_{ji}^2=[36(N-4)q^4+(240N-192)q^2+64N]/S^2$. Substituting
$q=NQ$ and averaging over iid snapshots, the exact normalized
variance averaged over sites and iid snapshots is

$$
\mathbb E\left[\frac1N\sum_i\sigma_i^2\right]
=\frac{P-1}{S^2}
\left[36(N-4)N^3 M_4+(240-192/N)N^2 M_2+64\right].
$$

Both moment coefficients are nonnegative for $N\ge4$, so this average
decreases weakly under shuffling. For $N\ge5$ and at least one competitor,
equality holds exactly when $T_4$ is permutation invariant. Invariance of
$T_4$ gives invariance of $T_2$ because
$(T_4)_{abdd}=(T_2)_{ab}$ for any site $d$. For shuffled targets
$\tilde t$, let $\bar m_4(\tilde t)$ be the conditional fourth moment
against an independent shuffled competitor. Since
$\bar M_4=\mathbb E_{\tilde t}[\bar m_4(\tilde t)]=N^{-4}\|\bar T_4\|_F^2$,
the deterministic stability criterion applies with $M_4$ replaced by
$\bar M_4$.

### Shuffling the common block

For $k=\lfloor N^{3/4}\rfloor$, independent shuffles send the two fixed
blocks to independent uniform $k$-subsets $A,B$ of the sites. Let
$H=|A\cap B|$. Conditional on $A,B$, the unsigned overlap numerator is
distributed as $H+R_{N-H}$. The $H$ common block sites contribute $+1$
each. At every other site the product contains at least one independent
fair spin, and these products are independent across sites.

For $r=1,2,3,4$, with $(a)_r=a(a-1)\cdots(a-r+1)$, counting ordered
tuples of distinct sites in the intersection gives
$\mathbb E[(H)_r]=(k)_r^2/(N)_r\sim N^{r/2}$. Ordinary powers have the
same leading terms because their expansions in falling factorials
have leading coefficient one. Expanding the conditional fourth moment
then gives

$$
N^4\bar M_4
=\mathbb E\left[H^4+6H^2(N-H)+3(N-H)^2-2(N-H)\right]
\sim (1+6+3)N^2.
$$

Thus $\bar M_4\sim10N^{-2}$, compared with $B_{N,4}\sim N^{-1}$ before
shuffling and $\mu_{N,4}\sim3N^{-2}$ for iid fair spins. The conditional
fourth moment is consequently $O_{\Pr}(N^{-2})$ over shuffled targets
by Markov's inequality. The scalar sufficient condition now gives
typical-target stability at every $P=o(N^2/\log N)$, including the
original comparison load $P=\lfloor N^{3/2}\rfloor$.

Shuffling preserves the total spin of each pattern and can leave
correlations in the shuffled law. Here it restores the iid fourth-moment
scale.

### Sharp typical-target constants

**Theorem 3 (leading fixed-point thresholds by target type).**
Each unsigned snapshot draws a block amplitude $B$ from a fixed
finite set of nonnegative numbers, independent of $N$, with
probabilities that may depend on $N$ and converge to a law $\nu$. Given $B=b$, it has a
uniform forced block of $\lfloor bN^{3/4}\rfloor$ plus spins and
independent fair spins elsewhere. Give each snapshot an independent
fair global sign. Let $P\log N/N^2\to\alpha\in(0,\infty)$, and set

$$
C(z)=\mathbb E_{B\sim\nu}\bigl[3+6(zB)^2+(zB)^4\bigr].
$$

For each amplitude $z$ of positive probability at every large $N$,
conditional on target amplitude $z$, the target is strictly stable
with probability tending to one if $\alpha<1/(2C(z))$, and has a
strictly energy-lowering flip with probability tending to one if
$\alpha>1/(2C(z))$. Away from the thresholds of the positive-mass
target types, the limiting typical-target stability probability is
$\nu(\{z:2\alpha C(z)<1\})$.

In particular, iid spins have $C(0)=3$, while the single shuffled
block of size $\lfloor N^{3/4}\rfloor$ has $C(1)=10$. In the
notation $P\sim N^2/(c\log N)$, the iid law is stable for $c>6$
and unstable for $c<6$. The shuffled block is stable for $c>20$
and unstable for $c<20$. The equality cases remain open.

**Proof.** Fix a target amplitude $z$ and write $k_z=\lfloor zN^{3/4}\rfloor$
and $K$ for the maximum block size in the finite family. Set $n=P-1$ and
$m=\lfloor N/\log^8 N\rfloor$. Fix a set $I$ of $m$ sites, and
write $A_0,A_j$ for the target and competitor blocks. Put
$\hat q_j=\sum_{\ell\notin I}t_\ell u_{j\ell}$
and $b_j=w(\hat q_j)$. The proof first controls the common weights
and then uses independent test sites to obtain the converse.

**Conditional fourth moment and concentration.** Given the target
snapshot and $A_j$, $\hat q_j$ has the law $D_j+R_{d_j}$, where
$D_j=\sum_{\ell\in A_j\setminus I}t_\ell$ and
$d_j=N-m-|A_j\setminus I|=N(1-o(1))$ uniformly. Given the
target and competitor amplitude $b$, $D_j$ is the sum of a sample
without replacement of size $k_b=\lfloor bN^{3/4}\rfloor$ from the
entries $t_\ell\mathbf 1_{\ell\notin I}$. Its conditional mean is
$D_b=(k_b/N)\sum_{\ell\notin I}t_\ell$. Hoeffding's bound gives
conditional $L^r$ deviation $O_r(\sqrt K)$ for each fixed $r\ge1$.

The outside target spin sum divided by $N^{3/4}$ tends to $z$ in
probability. The expected number of target block sites removed is
$k_zm/N=o(N^{3/4})$, and the sum of the remaining fair spins has
variance at most $N=o(N^{3/2})$. Thus $D_b/\sqrt N\to zb$ in
probability for each $b$. Given the target and $b$, the fourth
moment of $\hat q_j$ is the expectation of
$D_j^4+6D_j^2d_j+3d_j^2-2d_j$ over the competitor block. The conditional
$L^4$ bound on $D_j-D_b$ and uniform $d_j/N\to1$ give a normalized
fourth moment tending to $3+6(zb)^2+(zb)^4$. Averaging over
competitor types gives $\mathbb E[\hat q_j^4\mid t]/N^2\to C(z)$
in probability.

On targets with $\max_b|D_b|\le C_0\sqrt N$ for a sufficiently
large fixed $C_0$, an event of probability tending to one, the same tails give
$\mathbb E[|\hat q_j|^8\mid t]=O(N^4)$ uniformly. They also give
$\max_j|\hat q_j|=O(\sqrt{N\log N})$ with high probability by a
union bound over $n=O(N^2)$. Since competitors are independent
given the target, conditional Chebyshev now gives

$$
\sum_{j=1}^n b_j^2=(C(z)+o_{\Pr}(1))\,n/N^2,
\qquad \max_j b_j=O(\log N/N)
$$

with the maximum bound holding with high probability. Here
$N^2\mathbb E[b_j^2\mid t]\to C(z)$ in probability since
$S\sim6N^2$, and the conditional variance of $b_j^2$ is
$O(N^{-4})$ on the same target event.

**Removing test sites changes the weights by little.** Conditional
on $A_0,A_j$, the removed overlap is $H_j+R_{m-H_j}$ in law, where
$H_j=|I\cap A_0\cap A_j|$. Counting tuples as for the full overlap
gives, conditional on the amplitudes, $\mathbb E[(H_j)_r]
=(m)_r(k_z)_r(k_b)_r/(N)_r^2\le(m)_r(K/N)^{2r}$.
Expanding $e^{H_j}=(1+(e-1))^{H_j}$ then gives
$\mathbb E[e^{H_j}]\le\exp((e-1)m(K/N)^2)$. Markov and the fair
sign tail bound, followed by a union bound over competitors, yield

$$
\max_j |q_j-\hat q_j|
=O\bigl(m(K/N)^2+\log N+\sqrt{m\log N}\bigr)
=O(\sqrt N/\log^{7/2}N)
$$

with high probability. Since $|x_{ji}|=1$, factoring the difference
of squares gives
$\max_{j,i}|w(q_j-x_{ji})-b_j|=O(1/(N\log^3 N))$ on these events.
The Euclidean norm of the difference of these two sets of weights at
each site is thus $O(\sqrt n/(N\log^3 N))$ uniformly. Since the exact
coefficients have magnitudes $w(q_j-x_{ji})$, the triangle inequality
gives $\sigma_i^2=(C(z)+o_{\Pr}(1))n/N^2$ uniformly over all $N$ sites.
If $\alpha<1/(2C(z))$, choose a constant between $C(z)\alpha$ and $1/2$
and apply the conditional sign bound in Part 1.

**Independent test sites above threshold.** For $i\in I$ define

$$
Y_i=\sum_{j=1}^n (g_0g_j)x_{ji} b_j\mathbf 1_{i\notin A_j},
\qquad V_i=\sum_{j:i\notin A_j}b_j^2.
$$

Condition on the target snapshot, competitor blocks, competitor
spins outside $I$, and global signs. This fixes the weights, while
the fair spins used by different $Y_i$ are independent. The sums
$Y_i$ are therefore independent under this conditioning, with
variances $V_i$. Uniformly over sites the number of competitors
forced at a site is $O(nK/N)$ with high probability by a binomial
tail bound and a union bound. The site inclusion probability for each
competitor is at most $K/N$, and $nK/N$ grows polynomially when
$K>0$. For $K=0$ the count is zero.
With $\max_j b_j=O(\log N/N)$ this gives
$V_i=(C(z)+o_{\Pr}(1))n/N^2$ uniformly over $I$.

For the error between $Z_i$ and $Y_i$, condition instead on all
unsigned snapshots. The independent global sign products give an
error variance bounded by
$O((n/N^2)(\log^{-6}N+(K/N)\log^2 N))=O(\log^{-7}N)$
uniformly over $I$, by the weight difference and forced-site count
bounds. The conditional Rademacher bound and a union bound give
$\max_{i\in I}|Z_i-Y_i|\le1/\log N$ with probability tending to one.

Return to the conditioning under which the $Y_i$ are independent.
The variance and maximum-weight events for these sums depend only
on the revealed variables. Berry–Esseen bounds the normal
approximation error uniformly by
$C\max_j b_j/\sqrt{V_i}=O(\log N/\sqrt n)=N^{-1+o(1)}$.
If $\alpha>1/(2C(z))$, the Gaussian probability at the standardized
threshold $-(1+2/\log N)/\sqrt{V_i}$ is
$N^{-1/(2C(z)\alpha)+o_{\Pr}(1)}$, uniformly in $i$.
Fix $\beta\in(1/(2C(z)\alpha),1)$. With high probability over the
revealed variables, each test site then has conditional probability
at least $\tfrac12 N^{-\beta}$ of attaining
$Y_i\le -1-2/\log N$. As $mN^{-\beta}\to\infty$, conditional
independence implies that at least one site attains this value with
probability tending to one. Intersecting with the uniform error
event gives $Z_i\le-1-1/\log N$ at such a site. This proves the
strict instability claim.
[Berry–Esseen theorem](https://www.math.uci.edu/~rvershyn/papers/berry-esseen.pdf) ·
[Hoeffding, Section 6](https://userpages.cs.umbc.edu/lomonaco/f08/643/hwk643/Hoeffding.pdf#page=16)

### Loads above the critical window

**Corollary 4 (instability above the critical window).** Under the
pattern-law assumptions of Theorem 3, fix an odd integer $p\ge3$
and use the energy $E(s)=-\sum_j(s\cdot\xi^j)^p$. Suppose
$P\log N/N^{p-1}\to\infty$ and $P\le N^A$ for a fixed $A$.
Conditional on any target amplitude $z$ of positive probability
at every sufficiently large $N$, the target has a strictly
energy-lowering flip with probability tending to one.
For $p=3$, together with Theorem 2, this identifies the
typical-target capacity scale $N^2/\log N$ for every law in
Theorem 3.

The proof follows Theorem 3′ below and includes the cubic case.

Loads beyond every polynomial in $N$ are not treated here: the union
bounds over competitors would have to be replaced by moment bounds.

### Exact moment matches within exchangeable laws

**Corollary 5 (different thresholds at equal overlap moment).**
For each $r\in\{4,6\}$ separately, there are two coordinate-exchangeable,
globally sign-symmetric binary laws with the same $M_r$ at every
sufficiently large $N$. At $P\sim N^2/(30\log N)$, one law has
typical-target stability tending to one and the other has a strictly
positive limiting probability of target instability. At
$P\sim N^2/(10\log N)$ the order reverses: the first law has limiting
stability zero and the second a strictly positive limit. The pattern
types used in the construction have nonvanishing probabilities.

**Proof.** Let $F_{N,r}(b)$ be the $r$th normalized overlap moment
when both snapshots have block amplitude $b$. Thus $F_{N,r}(0)=\mu_{N,r}$.
For fixed $b>0$, the intersection counting
formula gives $\mathbb E[(H)_\ell]\sim (b^2\sqrt N)^\ell$ for every
fixed positive integer $\ell$. Hence $H/\sqrt N$ has ordinary
moments tending to those of the constant $b^2$. Conditional on $H$,
the remaining overlap is a sum of $N-H$ fair signs. Expanding its
even moments as above yields

$$
N^{r/2}F_{N,r}(b)\longrightarrow f_r(b^2),\qquad
f_4(x)=3+6x^2+x^4,\qquad
f_6(x)=15+45x^2+15x^4+x^6.
$$

The same limit holds for $b=0$ by the fair-spin formulas.
Compare the single-amplitude law $B\equiv1$ with a mixture of
amplitude $0$ and amplitude $2$, using amplitude $2$ with probability

$$
a_{N,r}=\sqrt{
\frac{F_{N,r}(1)-\mu_{N,r}}
     {F_{N,r}(2)-\mu_{N,r}}}.
$$

Whenever either draw has amplitude zero, its overlap has the
fair-spin law. Thus the mixture's $M_r$ is exactly
$\mu_{N,r}+a_{N,r}^2(F_{N,r}(2)-\mu_{N,r})=F_{N,r}(1)$.
The mixing probabilities converge to
$a_4=\sqrt{7/352}$ and $a_6=\sqrt{61/8656}$, both strictly
between zero and one. Conditional on either forced block, an
individual pattern has probability at most $2^{-(N-K)}$,
where $K=\lfloor2N^{3/4}\rfloor$. The same bound holds after
averaging over blocks, types and signs.

For the single-amplitude law, Theorem 3 gives $C(1)=10$. In the
mixture the two target types have $C(0)=3$ and
$C(2)=3+352a_r$, approximately $52.64$ for $r=4$ and $32.55$ for
$r=6$, so $C(2)>15$. At $\alpha=1/30$, Theorem 3 therefore gives
limiting stability $1$ for the single-amplitude law and $1-a_r$
for the mixture. At $\alpha=1/10$, it gives limiting stability
$0$ for the single-amplitude law and $1-a_r$ for the mixture.
The equal scalar moment conceals the two different conditional
variances even after all fixed site alignment has been removed.

### Odd polynomial energies

For fixed odd $p\ge3$ consider $E(s)=-\sum_j(s\cdot\xi^j)^p$ and put

$$
W_p(u)=(u+1)^p-(u-1)^p
=2\sum_{\substack{1\le\ell\le p\\\ell\ \mathrm{odd}}}\binom p\ell u^{p-\ell}.
$$

This is an even polynomial with positive coefficients, $W_p\ge2$, and
leading term $2pu^{p-1}$. For an overlap $\omega=gq$ and $y=gx$ with
$g,x\in\{\pm1\}$, write $u=q-x$. Since $p$ is odd and $x^\ell=x$
for odd $\ell$, the flip expansion gives

$$
\omega^p-(\omega-2y)^p=g^p\bigl[(u+x)^p-(u-x)^p\bigr]=g\,x\,W_p(u).
$$

The self term is $S_p=W_p(N-1)=N^p-(N-2)^p$. Define the normalized
odd-$p$ weight $w_p(u)=W_p(u)/S_p$, so that $0<w_p(u)\le1$ for
$|u|\le N-1$. The competitor coefficients are
$a_{ji}=x_{ji}\,w_p(q_j-x_{ji})$, the normalized cost at site $i$ is
$1+Z_i$ with $Z_i=\sum_j(g_0g_j)\,a_{ji}$, and
$\sigma_i^2=\sum_j w_p(q_j-x_{ji})^2$. In the cubic case
$W_3(u)=6u^2+2$, $S_3=S$, and $w_3=w$.

**Theorem 3′ (odd $p$).** Keep the pattern laws of Theorem 3 with
blocks of $\lfloor bN^{3/4}\rfloor$ spins, fix an odd integer $p\ge3$, let
$P\log N/N^{p-1}\to\alpha\in(0,\infty)$, and set

$$
C_p(z)=\mathbb E_{B\sim\nu}\,\mathbb E\bigl[(zB+G)^{2(p-1)}\bigr],
$$

with $G$ standard normal and independent of $B$. Then every conclusion
of Theorem 3 holds with the weights $w_p$ and with $C$ replaced by
$C_p$: a target of amplitude $z$ is strictly stable with probability
tending to one if $\alpha<1/(2C_p(z))$ and has a strictly
energy-lowering flip with probability tending to one if
$\alpha>1/(2C_p(z))$. Equivalently, the leading load is

$$
P\sim\frac{N^{p-1}}{2C_p(z)\log N},
$$

with prefactor $1/(2C_p(z))$. Iid spins have $C_p(0)=(2p-3)!!$ and
prefactor $1/(2(2p-3)!!)$, the Krotov–Hopfield benchmark constant,
which Demircigil et al. prove for the induced-field update. The single
shuffled block has $C_p(1)=\mathbb E[(1+G)^{2(p-1)}]$. For $p=5$ the
two values are $C_5(0)=105$ and $C_5(1)=764$, with prefactors $1/210$
and $1/1528$. For $p=3$ the theorem is Theorem 3.

**Proof.** Put $b_j=w_p(\hat q_j)$ and define $Y_i$ and $V_i$ as in
Theorem 3 with these weights. The proof of Theorem 3 uses three inputs
that depend on $p$; only these change.

*Weights and moments.* Conditional on the target and competitor
amplitude $b$, $\hat q_j=D_j+R_{d_j}$ as before. On the target event,
$(D_j-D_b)/\sqrt N\to0$ in every $L^r$, $D_b/\sqrt N\to zb$ in
probability, and the moments of $R_{d_j}/\sqrt N$ converge to those
of $G$. Hence $N^{-(p-1)}\mathbb E[\hat q_j^{\,2(p-1)}\mid t]\to C_p(z)$
in probability. Since $W_p(u)^2=4p^2u^{2(p-1)}+O(u^{2(p-2)}+1)$ and
$S_p\sim2pN^{p-1}$, also $N^{p-1}\mathbb E[b_j^2\mid t]\to C_p(z)$.
The same sub-Gaussian tails give
$\mathbb E[\hat q_j^{\,4(p-1)}\mid t]=O(N^{2(p-1)})$ on the target
event, so conditional Chebyshev gives
$\sum_jb_j^2=(C_p(z)+o_{\Pr}(1))\,n/N^{p-1}$, and
$\max_jb_j=O((\log N/N)^{(p-1)/2})$ with high probability.

*Removed test sites.* Use a smaller test set as the degree increases:

$$
m=\bigl\lfloor N/\log^{p+5}N\bigr\rfloor,
$$

which is the choice $\lfloor N/\log^8N\rfloor$ of Theorem 3 at $p=3$.
Keeping $\log^8$ for every $p$ would not work: the weight error
below would be $O(N^{-(p-1)/2}\log^{(p-9)/2}N)$, so the error variance
$O(\log^{p-10}N)$ no longer guarantees convergence to zero for
$p\ge11$. With the margin $1/\log N$ used below, the union bound over test sites is
already not guaranteed for $p\ge7$. With the $p$-dependent choice, the
bounds of Theorem 3 become:

- $\max_j|q_j-\hat q_j|=O\bigl(m(K/N)^2+\log N+\sqrt{m\log N}\bigr)
  =O(\sqrt N\log^{-(p+4)/2}N)$;
- since $|W_p'(u)|=O(|u|^{p-2}+1)$ and $|u|=O(\sqrt{N\log N})$, the
  weights move by $O(N^{-(p-1)/2}\log^{-3}N)$ uniformly in $j$ and $i$;
- the forced sites contribute
  $O\bigl((nK/N)\cdot\log^{p-1}N/N^{p-1}\bigr)=O(N^{-1/4}\log^{p-2}N)$
  to the variances;
- $mN^{-\beta}\to\infty$ for every $\beta<1$.

The triangle inequality then gives
$\sigma_i^2=(C_p(z)+o_{\Pr}(1))\,n/N^{p-1}$ uniformly over all sites,
and the conditional sign bound gives stability for
$\alpha<1/(2C_p(z))$.

*Converse.* The forced-site bound and the maximum weight give
$V_i=(C_p(z)+o_{\Pr}(1))\,n/N^{p-1}$ uniformly over $I$. The error
variance between $Z_i$ and $Y_i$ is
$O\bigl((n/N^{p-1})(\log^{-6}N+(K/N)\log^{p-1}N)\bigr)=O(\log^{-7}N)$,
so the conditional Rademacher bound gives
$\Pr(|Z_i-Y_i|>1/\log N)\le2\exp(-c\log^5N)$, and a union bound over
$I$ gives $\max_{i\in I}|Z_i-Y_i|\le1/\log N$ with probability tending
to one. Under the conditioning that leaves the test-site spins
independent, the Berry–Esseen error is bounded by

$$
\frac{C_{\mathrm{BE}}\sum_{j:i\notin A_j}b_j^3}{V_i^{3/2}}
\le \frac{C_{\mathrm{BE}}\max_j b_j}{\sqrt{V_i}}
=O\!\left(\frac{\log^{(p-1)/2}N}{\sqrt n}\right)
=O\!\left(N^{-(p-1)/2}\log^{p/2}N\right).
$$

These bounds hold uniformly over $I$ on an event of probability
tending to one. The last expression is $o(N^{-\beta})$ for every
$\beta<1$ because $p\ge3$ is fixed. The Gaussian lower-tail probability
at $-(1+2/\log N)/\sqrt{V_i}$ is
$N^{-1/(2C_p(z)\alpha)+o_{\Pr}(1)}$. Fix
$\beta\in(1/(2C_p(z)\alpha),1)$. Each test site then has conditional
probability at least $\tfrac12N^{-\beta}$ of attaining
$Y_i\le-1-2/\log N$, and $mN^{-\beta}\to\infty$, so conditional
independence gives such a site with probability tending to one. There
$Z_i\le-1-1/\log N<-1$, which is strict instability. ∎

**Proof of Corollary 4.** Put $L=\sqrt n/N^{(p-1)/2}$. Since
$\log n=O(\log N)$, the bounds above
hold, and $V_i=(C_p(z)+o_{\Pr}(1))L^2$. The error variance is
$O(L^2\log^{-6}N)$, so $\max_{i\in I}|Z_i-Y_i|\le L/\log N$ with
probability tending to one. The standardized threshold
$(1+2L/\log N)/\sqrt{V_i}$ is $O(1/L+1/\log N)$, and
$1/L^2=N^{p-1}/n=o(\log N)$, so the Gaussian probability at its
negative is $N^{-o(1)}$. The Berry–Esseen error is still
$O(\log^{(p-1)/2}N/\sqrt n)$. Here $n\gg N^{p-1}/\log N$, so
this error is $o(N^{-\beta})$ for every $\beta\in(0,1)$.
Each test site has conditional probability at least
$\tfrac12N^{-\beta}$ of attaining $Y_i\le-1-2L/\log N$ on a common
event of probability tending to one. Independence and
$mN^{-\beta}\to\infty$ give such a site with high probability.
The uniform error bound then gives $Z_i\le-1-L/\log N<-1$. ∎

For even $p$ the global signs cancel, $g^p=1$, and a competitor
contributes $x_{ji}W_p(q_j-x_{ji})/S_p$ with $W_p$ now an odd
polynomial. Two ingredients of the proof must be kept apart.

*Test-site independence survives.* The sums $Y_i$ are independent
across $i\in I$ because, given the revealed variables, they use
disjoint sets of fair competitor spins at the test sites. Their
Berry–Esseen approximation uses the same spins. Neither step uses the
global signs, so both remain available for even $p$.

*Sign cancellation is lost.* Given the snapshots, $Z_i$ is now
deterministic. The conditional Rademacher bound over the global signs,
which the proof uses for stability at all $N$ sites and for the error
between $Z_i$ and $Y_i$, is therefore unavailable. Both steps would
have to use the randomness of the snapshots instead. At a site
$i\notin A_j$ the term has conditional mean zero, because $u_{ji}$ is
fair and independent of $q_j-x_{ji}$. At a site in the competitor's
forced block, $x_{ji}=t_i$ is fixed by the target, and
$t_iW_p(q_j-t_i)$ has a conditional mean that is in general nonzero.
Even $p$ is not covered here.

## Finite-size simulation

[simulate_stability.py](simulate_stability.py) samples a codebook per
trial and evaluates all exact integer flip costs of its first pattern.
Running `python simulate_stability.py` with its defaults (NumPy, about
10 s) reproduces the table: one generator seeded with 215 is used in
sequence over $N=64,128,256$, iid before shuffled block, with 100
trials each. Within a trial all load columns share the target and
nested competitor sets. Columns are multiples of each law's asymptotic
load $N^2/(2c\log N)$; binomial standard errors are at most $0.05$.

Each "predicted" row is a heuristic, not a theorem. For a target with
magnetization $M$, a competitor's overlap numerator is $X+R_{N-k}$,
where $X$ sums the target over a uniform $k$-subset. The exact
conditional moments of $X$ (hypergeometric) and the cubic weight
polynomial give the site-averaged sign variance $\sigma^2(M)$. Treating
the $N$ sites as independent Gaussians gives the stability probability
$(1-\bar\Phi(1/\sigma(M)))^N$, which is then averaged over the law of
$M$. For iid spins, $k=0$ and the prediction does not depend on $M$.

| $N$ | Pattern law | $0.75\times$ | $1\times$ | $1.5\times$ | $2\times$ | $3\times$ | $4\times$ |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | iid | .96 | .89 | .63 | .35 | .03 | .03 |
| 64 | predicted | .97 | .87 | .53 | .24 | .04 | .01 |
| 64 | shuffled block | .98 | .93 | .74 | .54 | .29 | .17 |
| 64 | predicted | .96 | .90 | .70 | .52 | .26 | .13 |
| 128 | iid | .98 | .89 | .61 | .27 | .01 | .00 |
| 128 | predicted | .98 | .88 | .48 | .16 | .01 | .00 |
| 128 | shuffled block | .97 | .81 | .66 | .46 | .18 | .09 |
| 128 | predicted | .95 | .85 | .60 | .37 | .13 | .04 |
| 256 | iid | .98 | .87 | .46 | .12 | .01 | .00 |
| 256 | predicted | .98 | .89 | .42 | .09 | .00 | .00 |
| 256 | shuffled block | .95 | .82 | .54 | .27 | .04 | .01 |
| 256 | predicted | .95 | .84 | .53 | .28 | .07 | .01 |

Entries are the fraction of targets that were strictly stable. In
absolute load the shuffled block law loses stability first, consistent
with $c=10>3$. Measured in its own predicted load, it is more stable at
these sizes than the iid law. Two finite-size effects account for this
in the heuristic. The exact constant $c_N=N^{-2}\mathbb E[q^4]$, from
the expansion of $N^4\bar M_4$ above, is $8.3$, $9.4$ and $9.6$ at
$N=64,128,256$. The target's magnetization also fluctuates by a
relative amount $\sqrt N/k=N^{-1/4}$, which spreads the conditional
fourth moment across targets and broadens the stability curve.
Without the average over $M$, the block prediction at $N=256$ would be
$.99,.91,.48,.12,.00,.00$, too steep compared with the simulation.
The standard-error comparison uses only the first four columns,
$0.75\times$ to $2\times$, where every predicted probability is at
least $.09$. The $3\times$ and $4\times$ columns are not compared:
their probabilities are too small for a normal approximation at 100
trials. Measured in binomial standard errors at the predicted
probability, every prediction in the first four columns at $N=256$ lies
within $1.0$ of the simulation. At $N=64$ and $128$ the iid prediction
underestimates stability at $1.5\times$ and $2\times$ by $2$ to $3$
standard errors, and the block prediction at $N=128$ and $2\times$ by
about $2$, so the independent-site approximation is not exact at these
sizes. At $N=4096$ the averaged block prediction,
`predicted_stability(4096, 10, 512)`, is $.85$ at $1\times$
and $.29$ at $1.5\times$. The convergence toward the sharp threshold
of Theorem 3 is therefore slow. The 50% crossings at $N=256$ are not
resolved at 100 trials.

### Three-ensemble threshold comparison

[Figure (PDF)](figures/threshold_reversal.pdf) ·
[Raw counts (CSV)](figures/threshold_reversal.csv) ·
[Simulation script](simulate_threshold_reversal.py)

For $N=64,128,256,512$, the simulation evaluates every exact one-spin
flip cost of a stored target at each load. The three competitor laws
are iid fair spins, the single shuffled block, and the Corollary 5
mixture with its finite-$N$ fourth-moment-matching weight $a_{N,4}$.
There are 200 independent codebooks per size and target type. The
mixture curve combines 200 fair-target trials and 200 large-block
target trials with weights $1-a_{N,4}$ and $a_{N,4}$; the CSV gives
their separate counts. Adjacent loads share competitor prefixes
within each trial. Shading gives pointwise Wilson intervals, with
the mixture band formed by weighting its two 97.5% stratum intervals.

The ordering between the single block and the matched mixture
reverses between $c=10$ and $c=30$ at all four sizes. At $N=512$,
the stability rates at $c=10$ are $0.265$ for the single block and
$0.860$ for the mixture. At $c=30$ they are $0.965$ and $0.863$.
The mixture stays between $0.860$ and $0.864$ at the sampled
points from $c=10$ through $c=30$, before rising to $0.980$ near
$c=105.3$. At the latter load, $172$ of the $200$ large-block
targets are already stable. The reversal is visible at these
sizes, while the finite-size transitions are shifted relative
to the asymptotic thresholds.

### Recovery from a corrupted cue

[Figure (PDF)](figures/noisy_cue.pdf) ·
[Raw counts (CSV)](figures/noisy_cue.csv) ·
[Simulation script](simulate_noisy_cue.py)

The same four target strata are run for one synchronous pass of the
exact rule from a cue with $\lfloor\rho N\rfloor$ uniformly chosen
spins flipped, $\rho\in\{0,0.1,0.2,0.3\}$, at $N=128,256,512$ with
seed 20261208 and 200 trials per stratum. Ties count as errors. The
CSV records exact recoveries, corrected bits and wrong output bits.
The manuscript's corrupted-cue corollary and Section 4 discuss the
results.

### Gaussian approximation with per-trial variance

[Script](gaussian_heuristic.py)

`python gaussian_heuristic.py figures/covariance_reversal.csv` (or
`figures/noisy_cue.csv`) prints, for every size, noise level and
stratum, the observed 50% crossing and the crossing of an
independent-Gaussian-site approximation whose variance is the exact
site-averaged squared weight of a sampled trial. Both crossings are
interpolated linearly in $c$.

### Critical Curie–Weiss codebooks

[Figure (PDF)](figures/curie_weiss.pdf) ·
[Per-trial data (CSV)](figures/curie_weiss.csv) ·
[Summary (CSV)](figures/curie_weiss_summary.csv) ·
[Simulation script](simulate_curie_weiss.py)

Snapshots are sampled exactly from the critical Curie–Weiss law
(plus-spin count from its exact mass function, then a uniform set of
sites). The script evaluates every exact one-spin cost at
$N=128,256,512$, with seed 20261210 and 400 trials per size. It records
each trial's target magnetization and stability at each load, and a
per-trial-variance Gaussian approximation.

## Appendix. Supplementary results and algebra checks

### Atomic rare patterns and antipodal collisions

The laws of Theorem 1 have no atom of polynomial mass. Whole-codebook
stability can fail for a separate reason when a law has such an atom:
a stored pattern and its negative cannot both be strict fixed points.
This section isolates that mechanism, and its scope is limited to laws
with an atom. If every individual pattern has probability at most
$p_N$, then
$\Pr(\xi^a=\pm\xi^b)=\sum_x\Pr(x)[\Pr(x)+\Pr(-x)]\le2p_N$ for each
pair, so two of $P$ stored draws are equal or antipodal with
probability at most $P^2p_N$. For the laws of Theorem 1,
$p_N\le2^{-N/2}$, and this tends to zero at every polynomial load.

*Atomic mixture.* Fix $v\in\{\pm1\}^N$. Draw fair spins with
probability $1-\varepsilon_N$ and a uniformly signed copy of $v$ with
probability $\varepsilon_N$. Two exceptional draws have $|Q|=1$, so
$M_6=\mu_{N,6}+\varepsilon_N^2(1-\mu_{N,6})$, and
$\varepsilon_N=\sqrt{(B_{N,6}-\mu_{N,6})/(1-\mu_{N,6})}\asymp N^{-3/4}$ matches the
block ensemble of Theorem 1 exactly. A fair target gives every $q_j$
the law $R_N$, including when $u_j=v$, so the typical-target argument
of Part 1 applies unchanged. All exceptional competitors of a fixed
target share one weight vector $(a_{ji})_i$ and differ only in their
global signs; the argument includes them in the same sign sum, since
it needs only the marginal overlap law over snapshots.

**Proposition A.1 (atomic rare patterns).** Suppose
$\varepsilon_N\asymp N^{-3/4}$ in the atomic mixture. A typical target
is strictly stable with high probability at $P=o(N^2/\log N)$.
If $P\varepsilon_N\to\lambda\in[0,\infty]$, the probability of
whole-codebook failure tends to $(1-e^{-\lambda/2})^2$.

**Proof.** The typical-target claim was shown before the statement.
For the atomic mixture, let $\nu_+$ and $\nu_-$ count
exceptional draws of $v$ and $-v$. The energy is odd, $E(-s)=-E(s)$,
and a coordinate flip commutes with negation, so the flip costs
$\Delta(s,i)=E(s-2s_ie_i)-E(s)$ satisfy
$\Delta(-s,i)=-\Delta(s,i)$ for every state $s$ and site $i$. If both
$v$ and $-v$ are stored, at every site at least one of their two costs
is nonpositive, so the codebook cannot be strictly stable when
$\nu_+,\nu_->0$. The probability of this event is exactly

$$
1-2(1-\varepsilon_N/2)^P+(1-\varepsilon_N)^P
\ge 1-2e^{-P\varepsilon_N/2}.
$$

If $P\varepsilon_N\to\lambda>0$, this tends to
$(1-e^{-\lambda/2})^2$. If $P\varepsilon_N\to\infty$, the lower bound
shows that it tends to one; this needs nothing beyond
$0\le\varepsilon_N\le1$. For every $P=P(N)$, the whole-codebook failure
probability equals $1-2(1-\varepsilon_N/2)^P+(1-\varepsilon_N)^P+o(1)$;
the content is the case of bounded $P\varepsilon_N$, where
$P=O(N^{3/4})$ because $\varepsilon_N\asymp N^{-3/4}$. To see
this, union bound over pairs involving at least one fair-spin draw.
With high probability all such unsigned overlaps are
$O(\sqrt{N\log N})$. At this event the sign variance from those
competitors is $O(P\log^2 N/N^2)$ at each target and site. The
conditional sign bound and a union bound over the $NP$ costs show
that the self term plus those competitors gives positive costs for
every target. For this estimate, condition on the composition, the
unsigned snapshots, and the sign of the current target. The competing
signs stay independent and fair. On the overlap event, the union bound over targets and
sites gives failure probability at most
$NP\exp[-cN^2/(P\log^2N)]\to0$ for $P=O(N^{3/4})$ and a constant
$c>0$. On the event of no antipodal collision, strict positivity comes
from this part alone, because the remaining terms, all between
exceptional patterns, are then nonnegative.
"No antipodal collision" means $\nu_+=0$ or $\nu_-=0$: every
exceptional draw in the codebook, if there is any, is the same signed
vector $\sigma v$. At an exceptional target, each of the other
$\nu_\sigma-1$ copies has $q_j=N$, $x_{ji}=1$ and $g_0g_j=+1$, so it
contributes exactly $+1$ to the normalized cost $1+Z_i$. These
competitors reinforce the self term and never oppose it. Thus the
all-target transition occurs at
$P\asymp N^{3/4}$, while the typical-target guarantee
holds throughout $P=o(N^2/\log N)$.

### Whole-codebook stability after shuffling balanced exceptions

**Proposition A.2 (balanced exceptions).** Suppose the exceptional vector
in the atomic mixture of Proposition A.1 satisfies $|\sum_i v_i|=O(\sqrt N)$.
For any mixture weights $\varepsilon_N\in[0,1]$, after independent
site shuffling the whole codebook is strictly stable with probability
tending to one at $P=o(N^2/\log N)$.

**Proof.** After independent shuffling, fix any target
snapshot $t$. A fair competitor gives an overlap numerator with law
$R_N$. For an exceptional competitor, let $J$ be the uniform subset
occupied by the plus spins of $v$, and write $q=2\sum_{i\in J}t_i-\sum_i t_i$.
Its conditional mean is $(\sum_i v_i)(\sum_i t_i)/N=O(\sqrt N)$,
uniformly in $t$. Hoeffding's bound for sampling without replacement
gives $\Pr(|q-\mathbb E[q\mid t]|>x\mid t)\le
2\exp[-x^2/(8|J|)]$ for $|J|>0$. Using $|J|\le N$ and the uniform
mean bound gives constants $C,c>0$ such that, for either component,
$\Pr(|q|>a\sqrt N\mid t)\le C e^{-c a^2}$ for all $a\ge0$.
[Hoeffding, Section 6](https://userpages.cs.umbc.edu/lomonaco/f08/643/hwk643/Hoeffding.pdf#page=16)

For $P=o(N^2/\log N)$, a union bound over pairs implies that all
$|q|\le D\sqrt{N\log N}$ with high probability for a sufficiently
large constant $D$. For a fixed target, truncate the terms $1+q_j^4$
to zero beyond this cutoff. Conditional on the target, the
truncated terms are independent, bounded by $O(N^2\log^2 N)$,
with expectations $O(N^2)$ by the tail bound. Their sum has mean
$o(N^4/\log N)$. For any fixed $\eta>0$, Hoeffding's inequality for
independent bounded variables bounds the probability that this sum
exceeds $\eta N^4/\log N$ by
$\exp[-c_\eta N^4/(P\log^6 N)]$ for a constant $c_\eta>0$.
Union bounding this estimate over all $P$ targets and using the event
on which truncation changes no overlap gives
$\max_{\text{targets},i}\sigma_i^2\le c_*/\log N$ with high
probability, for any fixed $0<c_*<1/6$.
The sign bound then gives a probability of any nonpositive cost at
most $PN\exp[-\log N/(2c_*)]=o(1)$ on this event.
In this last union bound the target events may be dependent.
For each target separately, conditional on the snapshots and its
own global sign, the competing signs are independent and fair.

Thus shuffling lifts whole-codebook stability to $P=o(N^2/\log N)$
for this class of exceptions. The magnetization assumption matters:
for $v=(1,\ldots,1)$, every site permutation fixes $v$ and the
antipodal collision calculation still applies.

### Shared orthogonal transformations preserve the macroscopic obstruction

**Proposition A.3 (shared rotations).** A shared orthogonal
transformation, including a Hadamard rotation, preserves every
one-spin flip cost when the binary moves are carried along with the
rotation. For the shuffled block law with $k=\Theta(N)$ and
$P\to\infty$, a prescribed site of a typical target has a strictly
energy-lowering flip with probability tending to $1/2$ before and
after such a rotation.

**Proof.** For a common orthogonal transformation $U$,
transforming every memory and query gives
$(Us)\cdot(U\xi^j)=s\cdot\xi^j$. All overlap moments and the energy
are preserved under this change of coordinates. On the image of the
binary hypercube, the corresponding one-spin moves send $Us$ to
$U(s-2s_i e_i)$, where $e_i$ is the original coordinate vector. Every
flip cost is unchanged. Using ambient coordinate flips on the rotated
patterns instead would change the state space or the update rule.

In the shuffled block law with $k=\Theta(N)$,
$\mathbb E H=k^2/N=\Theta(N)$ and $\operatorname{Var}(H)=O(N)$
by the first two intersection factorial moments. It follows that
$q_j\stackrel{d}{=}H+R_{N-H}$ is at least a positive constant times $N$ with
probability tending to one, so $\bar M_4=\Theta(1)$. If $P\to\infty$,
Markov's inequality on the fraction of competitors below this
overlap gives a positive fraction above it with high probability,
even though these events share a target. Those competitors have
weights bounded away from zero at every site, so $\sigma_i^2$
diverges in probability. Each normalized competitor weight has
magnitude at most one because $|q_j-x_{ji}|\le N-1$.
Given the snapshots and the target sign, Berry–Esseen therefore
bounds the normal approximation error for $Z_i/\sigma_i$ by
$C/\sigma_i$. The standardized threshold $-1/\sigma_i$ tends to
zero, so $\Pr(Z_i<-1)$ tends to $1/2$. Preservation of flip costs
gives the same limit after applying $U$.
Quantizing rotated memories back to binary spins can change their
overlaps and defines a different dynamics.

### Lean companion

The [Lean companion](ShuffleVariance.lean) checks two integer
polynomial identities, the denominator-cleared orbit variance and
the cubic weight polynomial, while the stability theorems have
written probabilistic proofs. Both identities are polynomial in their
entries, so the same expansion gives them over $\mathbb R$, as the
projection identity requires for real-valued pattern laws; that step
is on paper. To rerun the check, run `lean ShuffleVariance.lean` from
this directory with the version in `lean-toolchain`.
