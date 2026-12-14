---
title: "The Single Crossover for Adjacency-Bounded 132-Avoiders"
date: "14 December 2026"
keywords: [132-avoiding permutations, Mayama–Akita P3, growth rates, Catalan numbers, exact certificate]
---

**Abstract.** We answer Problem P3 of Mayama and Akita. Their component
growth rates satisfy $\lambda_U(m)>\lambda_V(m)$ for $m=2,3,4$
and $\lambda_V(m)>\lambda_U(m)$ for every $m\geq5$.
The proof reduces the finite–finite component to a first-return matrix
of order $m-1$, uses a uniform rationally bounded comparison for
$m\geq50$, and gives exact positive-vector certificates for the remaining
48 parameters. The generating function has a simple dominant pole for
every fixed adjacency bound.

## 1. Definitions and the return matrix

We use the endpoint-state model in [Mayama and Akita, arXiv:2605.23519v1](https://arxiv.org/abs/2605.23519).
The two cyclic components $U_m,V_m$ have radii $r_U,r_V$ determined
by spectral radius one, with growth rates $1/r_U,1/r_V$.
Put $C_j=\frac1{j+1}\binom{2j}{j}$.
For $k\geq2$, let $c_{k,p}$ count the $132$-avoiding
permutations $\sigma$ of length $k-1$ satisfying $k-\sigma_1\leq p$;
set $c_{1,p}=1$. Then
$$
U_{p,j}(x)=c_{m-j,p}x^{m-j}
\quad(0\leq p,j\leq m-1).
$$
This note uses the transition direction *from* a recurrence equation
to the state on which it depends, the reverse of the dependency-graph
arrows in the reference; the matrix entries are unchanged.

In the finite–finite component, a split of size $k$ sends
$(p,q)$ to $(m-k,q-k)$ with weight $c_{k,p}x^k$. An append
sends $(p,q)$ to $(p-1,m-1)$ with weight $x$ if $p>0$.
Consider the states $(p,m-1)$, $0\leq p\leq m-2$, reached by an
append. Every possible block between returns consists of zero or
more splits followed by one append. The split-only matrix $N$ is
nilpotent since $q$ strictly decreases. Write the append matrix
as $AB$, where $B$ selects these $m-1$ states and $A$ carries
the append weights to them. With
$R=B(I-N)^{-1}A$, the determinant identity gives
$$
\det(I-W_{V_m})=\det(I-N)\det(I-R)=\det(I-R).
$$
The two positive spectral thresholds coincide. Equivalently, summing
split paths gives a first-return matrix on the append states; its
nonnegative entries increase with $x$, and the positive first zero
of each determinant is the corresponding spectral threshold.

A nonempty split prefix has total length $b\leq m-1$ and is an
arbitrary $132$-avoider subject to its initial threshold. Its
successive maximum decompositions identify its splits. Every threshold
on the first value after the first split is automatic within this
prefix: the remaining length is at most $m-1-k$ when the previous
split length was $k$. If the last split has length $k$, the final
value of the standardized prefix is $k$, and the append returns
to first threshold $m-k-1$.

For later use, the number of length-$b$ avoiders whose last value is
$k$ is $C_{k-1}C_{b-k}$. Indeed, if both ranges are nonempty,
all values greater than $k$ must precede all values less than $k$;
otherwise a low value, a high value and the final $k$ form a $132$.
The two blocks avoid $132$ independently, and this arrangement
creates no cross-block occurrence. This includes the cases in which
one block is empty.

## 2. A separator for every $m\geq50$

Let $w_h=C_{h-1}x^h$ and $S_b=\sum_{h=1}^b w_h$. Choose the unique
positive $x$ with $S_{m-1}(x)=1$. At $x=1/4$ even the infinite sum
is $1/2$, and at $x=7/25$ the 49-term sum exceeds 1. Thus
$1/4<x<7/25$ for all $m\geq50$. Also
$w_{h+1}/w_h<4x<28/25$, whence
$$
w_m \le \frac{3/25}{1-(25/28)^{49}}<\frac18.
$$
The fixed rational inequalities in this proof are checked in the
accompanying standard-library scripts.

### U has not reached its threshold

Suppose $r=r_U\le x$. A positive eigenvector $f$ with $U(r)f=f$
is nondecreasing in its row index because $c_{k,p}$ is. Normalize
$f_{m-1}=1$. The first two rows give $f_0=r$ and
$f_1\le r[1+S_{m-1}(r)]\le2r$, using $c_{k,1}=C_{k-2}$ for $k\ge2$.
Here weights and $S$ are evaluated at $r$.
The last row gives
$$
S_m(r)-1\ge w_m(r)(1-r)+w_{m-1}(r)(1-2r)>w_m(r).
$$
The strict inequality follows from $w_m(r)/w_{m-1}(r)<4r$ and
$1-2r>4r^2$ throughout $0<r\le7/25$.
But $S_{m-1}(r)\le1$, a contradiction. Hence $r_U>x$.

### V has passed its threshold

Use one-based return-state indices $a=p+1$ and put
$$
B_0=1,\qquad B_a=\frac{7}{25}B_{a-1}+\frac{13}{16}\frac{a+2}{2^{a+1}},
\qquad g_a=1-B_a.
$$
Take $g_0=0$. All actual coordinates of $g$ are positive.
For instance, $B_1<1$, and induction gives
$B_a\le(a+2)2^{-a}$, which is strict below 1 for $a\ge2$.

In row $a$, the empty split prefix contributes $xg_{a-1}$.
Each nonempty prefix of length $h-1$ contributes
$x^h g_{m-\sigma_{\mathrm{last}}}$, provided
$h-\sigma_1\le a$. Remove this initial restriction temporarily.
The loss from using $g$ instead of all ones on nonempty prefixes is
$$
L=\sum_{b=1}^{m-1} w_{m-b} S_b B_b.
$$
This uses the preceding factorization by last value; $b=m-k$
when the last value is $k$.

For a uniform $132$-avoider of length $n=h-1$, the initial deficit
$d=h-\sigma_1$ has mass proportional to
$d\binom{2n-d-1}{n-1}$. Consecutive mass ratios, for $1\le d<n$,
are at most $(d+1)/(2d)$, the ratios of the probability distribution
$d/2^{d+1}$ on positive integers. Therefore the ratio of the
two mass functions is nonincreasing (extend the finite mass with
zeros), giving stochastic domination by the latter distribution.
Its tail beyond $a$ is $(a+2)/2^{a+1}$.
There is no loss at $h=2$ since $a\ge1$, and
$S_m-w_1-w_2\le13/16$ by the bounds on $x,w_m$.
Thus the loss by restoring the initial restriction is at most
$(13/16)(a+2)2^{-a-1}$, since every $g_a\le1$.

Including the empty-prefix term yields
$$
(Rg)_a \ge S_m-L-xB_{a-1}-\frac{13}{16}\frac{a+2}{2^{a+1}}
\ge g_a+w_m-L .
$$
The empty term also covers row $a=1$: it is absent there, which
is exactly $xg_0=0$.

It remains to bound $L/w_m$. Termwise monotonicity of
$S_b(x)x^{-b}$ for $x\ge1/4$, together with the Catalan ratios,
gives
$$
\frac{w_{m-b}(x) S_b(x)}{w_m(x)}
 \le 4^b\frac{C_{m-b-1}}{C_{m-1}} S_b(1/4)
 \le \left(\frac{m}{m-b}\right)^2 S_b(1/4).
$$
For the last inequality multiply
$\frac{4C_{n-1}}{C_n}=\frac{n+1}{n-1/2}\le ((n+1)/n)^2$
for $m-b\le n\le m-1$.
For $1\le b\le49$, replace the ratio $m/(m-b)$ by $50/(50-b)$.
The resulting finite sum including $B_b$ is less than $941/1000$
even after the following tail is added. For $b\ge50$,
$m/(m-b)\le b+1$, $S_b(1/4)<1/2$, and
$B_b\le(b+2)2^{-b}$. The tail is therefore bounded by the
geometric majorant of $(b+1)^2(b+2)2^{-b-1}$ from $b=50$,
with ratio at most $11/20$. Its bound is below $1.34\cdot10^{-10}$.
In particular $L<w_m$. Hence $Rg>g$ componentwise, so its
spectral radius exceeds 1 at $x$, and $r_V<x<r_U$.

## 3. The 48 finite comparisons and the dominant pole

For $2\le m\le49$ use two sets of exact positive-vector certificates.
At a positive rational separator $x$, verify that all coordinates
of $Uu-u$ and $Rg-g$ have strictly opposed signs. The displayed
sign for $Uu-u$ is positive for $m=2,3,4$, and negative for
$m=5,\ldots,49$. The Collatz–Wielandt inequalities place the
spectral radii on opposite sides of one.
One program finds integer vectors using positive matrix iteration.
A separate set of vectors is validated by an exact calculation on
the original triangular split recursion; it does not use the
closed formula for the first-return entries. The choices of
separators are different. No floating-point claim is a proof premise.

For each $m\ge2$ the winning component is strict. Its Perron
eigenvalue crosses one with positive derivative at its positive radius:
differentiate against the positive left and right Perron vectors.
Its determinant therefore has a simple zero there. The other cyclic
components are nonsingular at that radius. The reference establishes
that this positive point is an actual pole of the enumeration
generating function and is the unique dominant point; this removes
any need to assume non-cancellation. Thus the pole is simple and
the leading asymptotic is a positive constant times the corresponding
exponential growth rate to the power $n$. The $m=1$ case is explicit
in the reference.

The reduction also improves the available general upper bound on
denominator degree. Each entry of the $(m-1)$-by-$(m-1)$
matrix $R$ has degree at most $m$. Column $j$ of $U$
is a single monomial power $m-j$, so the determinant
$\det(I-U)$ has degree at most $m(m+1)/2$. Including the
one-state factor $1-x$ yields the upper bound
$(3m^2-m+2)/2$ for a denominator before cancellation. This is
an upper bound, not a claim that the degree is attained.

## References and scope

- T. Mayama and D. Akita, *Finite-state enumeration of
  adjacency-constrained 132-avoiding permutations*, 2026,
  [arXiv:2605.23519v1, Section 5](https://arxiv.org/html/2605.23519v1#S5).
- *Strict growth and the Catalan limit for adjacency-bounded
  132-avoiding permutations*, [ProveIt research report](https://github.com/VladimirReshetnikov/ProveIt/blob/main/SetTheory/Cardinals/docs/reports/enumerative-combinatorics/adjacency-bounded-132-avoiders/README.md).
  It certifies a finite range for P3, explicitly leaves the
  all-parameter ordering open, and obtains asymptotics on the
  growth constant that are not claimed as new here.
