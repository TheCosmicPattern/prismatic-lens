# Proofs

The proofs specify the bases, periods and starting positions to which each
claim applies. Bracketed tags identify exact finite comparisons in
`verification/verify_lens.py` or `python3 prism.py selftest`. Section 4
attributes the class-number formula, and §4b states the splitting theorem
used in its density calculation.

## 0. The setting

Let `r` be a positive integer and put

    n = 2^r - 1,     k = n - r,     b = n + r = 2^r + r - 1.

Here `r` counts the check bits, `n` is the code length, and `k=n−r` counts
the data bits. This family uses radix `b=n+r`. Three check bits give
`n=7`, `k=4` and base ten.

`Phi_d` is the `d`-th cyclotomic polynomial: `Phi_1(x) = x - 1`,
`Phi_2(x) = x + 1`, `Phi_3(x) = x^2 + x + 1`, `Phi_6(x) = x^2 - x + 1`, and
`x^6 - 1 = Phi_1 Phi_2 Phi_3 Phi_6`.

Two inequalities are used several times.

**(A)** `2^r >= r^2` for `r >= 4`. It holds at 4 (16 = 16). If it holds at
`r >= 4` then `2^(r+1) >= 2r^2 >= (r+1)^2`, because `r^2 >= 2r + 1` for
`r >= 3`.

**(B)** `k >= 2r + 2` for `r >= 4`. At 4, `k = 11 >= 10`. Passing from `r` to
`r + 1` raises `k` by `2^r - 1 >= 15` and `2r + 2` by 2.

### A remainder walk through changing bases

The same native relation permits a different integer base $b_j\ge2$ at **every** step. For a denominator $q\ge2$ and starting $0\le r_0<q$, define $b_jr_j=qd_j+r_{j+1}$ with $0\le r_{j+1}<q$. Each digit satisfies $0\le d_j<b_j$. For any finite word of bases, put $P=\prod_{j=0}^{n-1}b_j$ and $D=\sum_{j=0}^{n-1} d_j\prod_{i=j+1}^{n-1}b_i$ (empty products are one). Repeated substitution gives the exact return

$$P r_0=qD+r_n,\qquad r_n\equiv P r_0\pmod q.$$

Induction proves it: append a base $b$, replacing $(P,D,r)$ by $(bP,bD+d,r')$ with $br=qd+r'$. It follows that $D=\lfloor Pr_0/q\rfloor$ and that every two base words with the same product have the same mixed-radix integer and final remainder, not necessarily the same digits or intermediate orbit. Example for $q=7,r_0=1$: bases $(2,5)$ give digits $(0,1)$ and remainders $1,2,3$; bases $(5,2)$ give digits $(0,1)$ and remainders $1,5,3$. To see different digits as well, take $q=7,r_0=3$: $(2,5)$ gives $(0,4)$, $(5,2)$ gives $(2,0)$, both with $D=4$ and $r_n=2$. The endpoint is a coarser reading than the evolving scene.

This elementary mixed-radix consequence preserves the actual remainder and admits arbitrary finite variability without selecting a privileged base. It is not a new priority claim about mixed radix. Exact replay of all 23,625 combinations of $2\le q<20$, admissible $r_0$ and three bases from 2–6 passed:

```python
from itertools import product
from math import prod
for q in range(2,20):
    for r0 in range(q):
        for bases in product(range(2,7),repeat=3):
            r,D = r0,0
            for b in bases:
                d,r = divmod(b*r,q); D = b*D+d
            if (D,r) != divmod(prod(bases)*r0,q):
                raise RuntimeError((q,r0,bases))
```
 Compare [the changing-carrier return](https://github.com/TheCosmicPattern/axioms/blob/main/axioms/residual_closure.md#source-arity-and-retained-return): preserving an endpoint or a norm need not preserve intermediate dynamics.


### Several base words, one actual initial mark

Suppose several products $P_i$ started at the same mark $r$. If the endpoints $s_i$ admit one solution $r^*$, every alternative differs by $\delta$ with $q\mid P_i\delta$ for every $i$. By Bézout this is exactly $q\mid g\delta$ for $g=\gcd(q,P_1,\ldots,P_m)$. Thus $r=r^*+(q/g)k$ gives $g$ choices among all $q$ marks. Keep any further restrictions on the starts. A quotient $D_i$ with its endpoint fixes $r=(qD_i+s_i)/P_i$ if the result is integral, admitted and compatible with all other endpoints.

At $q=12$, zero endpoints for products 4 and 6 leave $\{0,3,6,9\}\cap\{0,2,4,6,8,10\}=\{0,6\}$. Quotient 1 at product 4 would select the excluded mark 3. Quotient 2 selects 6. Now **every digit in both walks follows if we know the bases in order**. With only the second product 6, the same start 6 gives digits $(1,0)$ in bases $(2,3)$ and $(1,1)$ in bases $(3,2)$. Both give quotient 3. Compare [the nonuniform trace fibres](https://github.com/TheCosmicPattern/axioms/blob/main/axioms/residual_closure.md#when-differences-and-traces-retain-nonuniform-freedom).

## 1. The five identities, and where each holds

At `r = 3` the number `10^6 - 1 = 999999` splits as `9 x 11 x 111 x 91`, and

    Phi_1(10) =   9 = r^2
    Phi_2(10) =  11 = n + k
    Phi_3(10) = 111 = r (2^k + n r)       = 3 x 37
    Phi_6(10) =  91 = n (2n - 1)          = 7 x 13
    999999 / 7 = 142857 = r^3 (n + k)(2n - 1)(2^k + n r) = 27 x 11 x 13 x 37.

**Theorem 1.** For a positive integer `r`, with `n`, `k`, `b` as above:

1. `Phi_1(b) = r^2` holds exactly for `r = 1, 2, 3`.
2. `Phi_2(b) = n + k` holds exactly for `r = 3`.
3. `Phi_3(b) = r (2^k + n r)` holds exactly for `r = 3`.
4. `Phi_6(b) = n (2n - 1)` holds exactly for `r = 3`.
5. `(b^(n-1) - 1) / n = r^3 (n + k)(2n - 1)(2^k + n r)` holds exactly for `r = 3`.

Nothing is assumed about `r` or `n` being prime. [4a, 4b, 4c, 4d]

*Proof of 1.* `b - 1 = 2^r + r - 2`, so the identity says `2^r = r^2 - r + 2`.
That is `2 = 2` at 1, `4 = 4` at 2, `8 = 8` at 3 and `16 = 14` at 4. For
`r >= 4`, (A) gives `2^r >= r^2 > r^2 - r + 2`.

*Proof of 2.* `b + 1 = 2^r + r` and `n + k = 2n - r = 2^(r+1) - 2 - r`. They
are equal exactly when `2^r = 2r + 2`, that is `2^(r-1) = r + 1`. This reads
`1 = 2`, `2 = 3`, `4 = 4` at `r = 1, 2, 3`. At 4 it reads `8 = 5`, and from
there the left side doubles while the right side grows by one.

*Proof of 4.* With `b = n + r`,

    b^2 - b + 1 = n^2 + 2nr + r^2 - n - r + 1,     n(2n - 1) = 2n^2 - n,

so the identity says `n (n - 2r) = r^2 - r + 1`. At `r = 1, 2, 3` this reads
`-1 = 1`, `-3 = 3`, `7 = 7`. For `r >= 4`: `n - 2r = 2^r - 1 - 2r` is 7 at
`r = 4` and grows after that, and `n >= r^2 - 1` by (A); so
`n (n - 2r) >= 7r^2 - 7 > r^2 - r + 1`.

*Proof of 3.* At `r = 1, 2, 3` the two sides are `7` and `2`, `31` and `16`,
`111` and `111`. For `r >= 4`, since `r <= 2^r` we have
`b + 1 = 2^r + r <= 2^(r+1)`, and by (B) `2^k >= 2^(2r+2) = (2^(r+1))^2`. So

    b^2 + b + 1 < (b + 1)^2 <= 2^k < r (2^k + n r).

*Proof of 5.* At `r = 1` the left side is `(2^0 - 1)/1 = 0` and the right
side is `1 x 1 x 1 x 2 = 2`. At `r = 2` they are `(5^2 - 1)/3 = 8` and
`8 x 4 x 5 x 8 = 1280`. At `r = 3` they are `142857` and
`27 x 11 x 13 x 37 = 142857`.

Let `r >= 4`. Since `b > n`, `b^(n-1) - n b^(n-2) = b^(n-2)(b - n) >= 1`, so
the left side is at least `b^(n-2) > 2^(r(n-2))`.

For the right side: `r <= 2^(r/2)` for `r >= 4`, so `r^3 <= 2^(3r/2)`. Both
`n + k` and `2n - 1` are below `2^(r+1)`. And `n r < 2^r x 2^(r/2) = 2^(3r/2)
<= 2^k` by (B), so `2^k + n r < 2^(k+1) = 2^(n-r+1)`. Multiplying, the right
side is below `2^(n + 5r/2 + 3)`.

It remains that `r(n - 2) >= n + 5r/2 + 3`, that is `(r - 1) n >= 9r/2 + 3`.
With `n >= 15` it is enough that `15(r - 1) >= 9r/2 + 3`, which holds for
`r >= 2`. So the left side exceeds the right side for every `r >= 4`. ∎

**Scope of the divisibility condition.** Replacing item 3 by the weaker
condition that `r` divides `Phi_3(b)` admits a composite solution, `r = 57`
[4-twin]. Stated as full equalities, each of items 2 to 5 forces `r = 3`
uniquely over every positive integer.

**What it does and does not say.** The five expressions on the right were
chosen by looking at 142857. Theorem 1 says that, once those expressions are
fixed, `r = 3` is the only place they are met. It does not say that no other
family of expressions would fit some other number: `verify_lens.py` item
6-twin lists fourteen numbers between 100000 and 200000 whose prime-power
blocks can all be read as expressions in `7, 4, 3`.

The members of the family with fewer divisors have a smaller scene. At `r = 2`
(`n = 3`, `b = 5`) the period of `1/3` is 2, so there are only `Phi_1(5) = 4`
and `Phi_2(5) = 6`, and no `Phi_3` or `Phi_6` for items 3 and 4 to be about
[5-scene]. Items 3 and 4 as written above are equalities between integers and
are false there; the point is that at `r = 2` they are not statements about
the expansion at all.

### Classification of the fifteen-expression grammar

Fix the original grammar, as implemented in the verifier:

    r, r^2, r^3, k, n, n+k, 2n-1, n-1, n+r,
    2^k, 2^k+nr, 2^r, nr, nk, n(n-1).

For $r\ge2$, put $n=2^r-1$, $b=n+r$, $k=n-r$ and $Q=(b^{n-1}-1)/n$. Say the weak test passes when $Q$ is integral and every maximal prime-power block of $Q$ belongs to the grammar. This is a full-exponent quotient test: if the actual period is shorter than $n-1$, its shorter block is a different quantity.

**Theorem 1a.** The weak test passes exactly at $r=2,3$. The four-block cyclotomic alignment occurs only at $r=3$.

*Proof.* At $r=2$, $(n,k,b)=(3,1,5)$, $Q=8=r^3$: the weak test passes, but there are only two cyclotomic layers and no four-block alignment. At $r=3$, $Q=142857=27\cdot11\cdot13\cdot37$.

At $r=4$, $(n,k,b)=(15,11,19)$ and $Q=53267112385525608\equiv8\pmod{16}$. Its maximal power of two is 8, absent from the grammar, so it fails.

For every $r\ge5$, no two of $r,r^2,r^3$ can be different maximal prime-power blocks (if any is a prime power, all have the same prime). Nor can both $2^k$ and $2^r$ occur. The expression $n(n-1)$ is never a prime power since its two factors are coprime and greater than one. With no primality or parity assumption on $r$, an upper bound on the product of all admissible blocks is therefore
$$
C=r^3 2^k\,k\,n(n+k)(2n-1)(n-1)(n+r)(2^k+nr)(nr)(nk).
$$
For $r\ge5$ we have $n\ge6r$, $k\ge2r$, $r,n,k,n-1<2^r$, $n+k,2n-1,n+r<2^{r+1}$, and $nr,nk<2^{2r}\le2^k$. The first two inequalities hold at 5 and persist as $n$ nearly doubles. Multiplying gives $C<2^{2k+13r+4}=2^{2n+11r+4}$. As in Theorem 1(5), $Q>2^{r(n-2)}$, and
$$r(n-2)-(2n+11r+4)=(r-2)n-13r-4\ge6r(r-2)-13r-4>0.$$
Consequently $Q>C$ and cannot pass. Nonintegral quotients are not inputs to the integer factorization grammar. The identity $\Phi_2(b)=n+k$ independently forces $r=3$ by Theorem 1(2). This proves the classification for every integral canonical full-exponent quotient, including composite lengths. ∎

The distinction is important: a grammar that recognizes all prime-power blocks is not the same relation as a prescribed alignment of cyclotomic layers. The small $r=2$ scene is a genuine positive example of the first and a failing twin of the second. Neither theorem is a claim about all arbitrary digit integers.

## 2. The two halves

**Theorem 2.** Let `n >= 3` and `b >= 2` have no common factor, let the period
`m` of `1/n` in base `b` be even, and suppose `b^(m/2) = -1 (mod n)`. Write
`H = b^(m/2)` and `Q = (H + 1)/n`. Then the repeating block has first half
`Q - 1` and second half `H - Q`, and

    first + second  = H - 1                     (the block of m/2 top digits)
    second - first  = (n - 2) Q
    1/n - (Q - 1)/(H - 1) = (n - 2) / (n (H - 1)).

[7a, 7b, 7d]

*Proof.* The block is `(H^2 - 1)/n = (H - 1) Q = (Q - 1) H + (H - Q)`. Since
`1 <= Q <= H`, the number `H - Q` lies in `0 .. H - 1`, so this is the
division of the block by `H`: the first half is `Q - 1` and the second is
`H - Q`. Their sum is `H - 1`. Their difference is `H - 2Q + 1 = nQ - 2Q`,
because `nQ = H + 1`. Finally
`(H - 1) - n(Q - 1) = H - 1 - (H + 1) + n = n - 2`. ∎

At `n = 7`, `b = 10`: `Q = 143 = 11 x 13`, `142 + 857 = 999`,
`857 - 142 = 5 x 143`, `1/7 - 142/999 = 5/6993`. The 5 is `n - 2` in both
places. It also equals half the base (`b/2`), but only at `r = 3`:
`n - 2 = b/2` means `n = r + 4`, that is `2^r = r + 5`, which reads
`2 = 6`, `4 = 7`, `8 = 8` at `r = 1, 2, 3` and fails from 4 on, where
`2^r >= 16 > r + 5` and the gap widens [7c]. The same theorem gives, for
`1/13`, `923 - 076 = 847 = 11 x 77`.

Which part of this conclusion identifies the fraction? All half-blocks
`A,C` with `A+C=H-1` give the repeating value
`(HA+C)/(H²-1)=(A+1)/(H+1)`. Transferring one unit from `C` to `A`,
while both remain valid blocks, preserves their sum and increases that
value by `1/(H+1)`. In decimal, both `142|857` and `143|856` have
complementary halves. Repeating them gives `143/1001 = 1/7` and `144/1001`,
respectively. The fixed denominator and numerator in Theorem 2 select
the first arrangement. [7-twin]

### Which way does the difference point?

Take any start $0\le x<n$ and any two successive blocks with the same place product $H$. Their bases may differ internally. Write $Hx=nA+y$ and $Hy=nC+z$ by division, keeping the remainders. Then

$$n(H-1)\left(\frac{x}{n}-\frac A{H-1}\right)=y-x,\qquad
n(C-A)=(H+1)(y-x)+x-z.$$

Both equations follow by subtraction. Repetition of the first block alone means repeating its base word too. For a return $z=x$, the one signed difference accounts for both comparisons. Without a return the last term matters even for identical printed blocks. At $x=1,n=7,H=2$, both blocks are zero but $x,y,z$ are $1,2,4$. [7-cuts]

At the same $n=7,H=2$, a start of zero also prints two zeros. Its remainders are $0,0,0$. Keeping the next two binary digits distinguishes the starts: $1/7$ continues with $10$, while zero continues with $00$. In every base the zero start returns to itself; its two zero blocks sum to zero, whereas complementary blocks sum to $H-1$.

For $x>0$ write $q=n/\gcd(x,n)$. The complement $y=n-x$ occurs exactly when $q\mid H+1$. This implies $z=x$, while $n=8,H=3,x=1$ returns through 3 without the complement. Under complementation the signed difference is $n-2x$. For $H=1000,n=7$ it runs through $5,1,3,-5,-1,-3$ in the decimal remainder order. Reduced modulo seven it lists the **predecessors** because $10(-2)\equiv1$. At $H=125$ the same complements hold and the difference now lists **successors** in base five.

This also explains the [rotation with bit complementation](../action_side.py). For a word of width $w$, cyclic left rotation is doubling modulo $2^w-1$. Complementation negates that residue. On the words $1,\ldots,6$ at width three, this is exactly the missing numerator that would make two copies of $x/7$ sum with a third fraction to a whole number. On the full word set, zero and seven exchange, even though their common residue is fixed.

More generally, $k$ copies of $x$ require $v=-kx\bmod n$ for a whole sum. For any positive product $B$ of radix steps,

$$Bv=x\pmod n\iff q\mid Bk+1,\qquad Bx=v\pmod n\iff q\mid B+k.$$

Substitute for $v$ and cancel the common divisor of $x$ and $n$. Both may hold, for example $n=3,x=1,k=1,B=2$. Neither need hold. When $v=0$ a proper fraction cannot supply that extra place. To retain the distinctions inside a word of bases, use **every prefix product** in these tests. For bases $(2,5)$ and $(5,2)$ on the sevenths, the intermediate places differ for every nonzero start while both products act as ten. A step of seven joins all starts at zero. [7-shared]

### Can the direction be recovered after erasing the numbers?

Suppose the occurrences consist of at least two copies of each nonzero residue modulo $n\ge2$, with arbitrary multiplicities. Keep the occurrences distinct, erase their values, and retain exactly which selections of two or three distinct occurrences have sum zero. These hypotheses concern complete incidence. An unread selection provides no exclusion.

**Theorem.** These data recover the addition table up to relabelling and therefore the simultaneous steps of every specified radix on the recovered types. No choice of first occurrence is necessary. [7-incidence]

* Each non-self-complementary type and its negative form a complete bipartite component of the two-occurrence sums. Both sides have at least two members. A self-complementary type forms a complete graph on its copies, including the possibility of just two. Thus the components recover the types and their negatives even at an even denominator. Adjoin the additive identity as a value with no recorded occurrence.
* For opposite types the sum is zero. For other nonzero types $u,v$, the completing type in a triple is $-(u+v)$. This holds also for $u=v$. Two copies suffice except when the entire triple must share one type. If two copies of $u$ are used, $2u\ne0$ and no third occurrence completes them, the only possibility is $-2u=u$ with exactly two copies available. Hence even this absence specifies the sum. For example two copies each of $1/3$ and $2/3$ have no successful triples.
* Every compatible naming preserves this addition, so it commutes with multiplication by every integer. A naming may change the generator, but it cannot change the step on the recovered types. Within each type the individual copies remain interchangeable. If several bases are possible, $b$ and $c$ agree on a set of starts exactly when each of their reduced denominators divides $b-c$. This follows by testing $(b-c)x=0$ at every start.

The proof of the addition table also works in any finite abelian group with at least two occurrences per nonzero element. The [implementation](../action_side.py) checks the cyclic case by constructing a cyclic labelling and replaying the full incidence. It cannot certify that unreported observations were actually made.

This recovers the whole sums of **every** size. For a selection with total $s$, the possible additional occurrences are exactly the unused copies of $-s$. An empty answer can mean that $s=0$ or that all copies of $-s$ are already participating. Under the hypotheses the recovered addition table distinguishes these cases without requiring another copy. If occurrence identities across observations are lost, counts of completions cannot substitute for these sets.

**What changes with participation?** With just one of each seventh, the complements and two whole triples admit twelve namings. The unused contacts constitute a hexagon, since they connect the two triples with a matching removed. Any symmetry of that hexagon preserves both the complements and the triples. Double just one seventh. The triple using both copies has its single occurrence at the decimal predecessor. This distinguishes the direction. With one of each of the first four sevenths only $3+4$ and $1+2+4$ survive, so exchanging 1 and 2 preserves all whole sums. [7-direction, 7-loss]

### What can be recovered through gaps in the triples?

At sevenths, keep the complete two-occurrence information above. Leave any number of the triples unread. With two copies of every nonzero seventh, **two well-chosen triples** among the 28 whole triples suffice to reconstruct the decimal step on every type. Keeping **sixteen** can still leave it ambiguous. All sixteen triples of types 124 and 356 agree under the exchange of 2 and 4 together with 5 and 3. That exchange changes the decimal successor of 1 from 3 to 5.

Here 133 uses two distinct copies of 3. The printed digits name places in the example. Their numerical labels are hidden from the reconstruction. Compare four ways of knowing the same step.

| Evidence about triples | Minimum | Example or strategy |
|---|---:|---|
| Selected whole triples certifying this step | 2 | 124 and 133 |
| Selected nonwhole triples certifying this step | 4 | 123, 112, 122 and 113 |
| Observations chosen in response to earlier answers, worst case | 4 | Separate possible orders of the complementary types, then distinguish the remaining alternatives |
| Observations fixed in advance, worst case | 5 | Compare the eight possible steps on the same five triples |

**Why these minima?** The complements identify three sets of opposite types. Assign them to the three numerical opposites and choose a sign in each. The $6\cdot 8=48$ assignments describe eight different addition tables. Each has six namings by multiplication by a nonzero residue. These are also exactly the eight possible decimal steps. Commuting with multiplication by 3, a six-cycle, fixes the whole naming once the image of 1 is known.

Draw a vertex for each table. Join the tables that accept the same triple. [Enumerating the assignments](../verification/verify_lens.py) gives two complete graphs on four vertices with four disjoint edges joining corresponding vertices. Each informative triple belongs to exactly the two tables at one edge. An unread triple says nothing. A nonwhole triple excludes both ends of its edge. Triples accepted nowhere exclude nothing. The edges between the graphs represent triples of distinct types. With two copies each, those edges have 16 occurrence triples apiece. Each internal edge has four, involving a repeated type. Larger multiplicities change the counts. The same edges remain available with at least two copies each.

* Two different edges meeting at a vertex certify it. For the doubled case this permits $16\cdot12+3\cdot4^2=240$ selections of two whole triples per table. One edge leaves both ends. Negative evidence must cover the other seven vertices, requiring at least four edges. The four nonwhole triples displayed above do so. Removing any one leaves an alternative.
* Test three of the disjoint joining edges until one succeeds or the fourth is forced. An internal edge through one survivor distinguishes the ends. Three questions cannot suffice. After one negative answer at least six candidates remain and two questions admit at most four answer patterns.
* With fixed observations two isolated vertices would be indistinguishable, as would the ends of a component consisting of a single edge. So at least seven vertices need coverage in components of at least three vertices each. Four edges can cover at most six vertices under that condition. A path on four vertices within one graph and a path on three in the other distinguish all eight, including the remaining isolated vertex.

This comparison uses the same occurrences throughout. Marking an unread triple as nonwhole can eliminate the true table. Compare [closing a gap by changing the selections](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/RESEARCH.md#can-the-missing-places-change-who-participates). The observations and the permitted changes differ there.

## 2a. What a cyclic number inherits

**Statement.** Let `p` be a prime whose decimal expansion has full period
`m = p - 1`, so that its block `(10^m - 1)/p` is a cyclic number. Among the
primes 3, 7, 11, 13, 37 other than `p` itself, the block is divisible by 3 and
by 11 always, and by 7, 13 and 37 exactly when 6 divides `m`. [9, 9-why]

*Proof.* Such a `p` is odd and is none of 3, 11, 13, 37, whose periods 1, 2,
6, 3 are not full. Let `q` be one of the five primes, other than `p`. Since
`q` is not `p`, it divides the block exactly when it divides `10^m - 1`, that
is, exactly when the period of `1/q` divides `m`. Those periods are 1 for 3,
2 for 11, 3 for 37, and 6 for 7 and for 13. As `m = p - 1` is even, 1 and 2
divide it: 3 and 11 always divide the block. And 7 and 13 divide it exactly
when 6 divides `m`; so does 37, because 3 dividing an even number is 6
dividing it. ∎

The divisor `11` enters specifically because `m` is even: `1/37` has odd
period `3`, and its block `027` is not divisible by `11`.

### Exact prime-power inheritance in every base

**Theorem 2b (application of the standard lifting-the-exponent identity).** Let $b\ge2$, $m\ge1$ and a positive integer $N$ divide $b^m-1$. Put $B=(b^m-1)/N$; when $m=\mathrm{ord}_N(b)$ and $N>1$ this is the repetend of $1/N$, allowing leading zeroes. For every odd prime $q$ not dividing $b$, set $d=\mathrm{ord}_q(b)$. Then

$v_q(B)=\begin{cases}
0,&d\nmid m,\\
v_q(b^d-1)+v_q(m/d)-v_q(N),&d\mid m.
\end{cases}$

Indeed $q$ divides $b^m-1$ exactly when $d$ divides $m$. In that case apply the elementary lifting-the-exponent identity to $(b^d)^{m/d}-1$ and subtract the valuation of the denominator. For completeness, if $q=2$ and $b$ is odd, the numerator valuation is $v_2(b-1)$ for odd $m$, and $v_2(b-1)+v_2(b+1)+v_2(m)-1$ for even $m$; subtract $v_2(N)$. If $q$ divides $b$, its valuation is zero. These identities follow by expanding powers: for odd $q\mid x-1$, raising $x$ to $q$ increases $v_q(x-1)$ by one, while raising to an exponent coprime to $q$ preserves it. For $q=2$ and odd $x$, an odd exponent preserves the valuation, first squaring adds $v_2(x+1)$, and each subsequent squaring adds one.

In base ten the orders of $3,11,37,7,13$ are $1,2,3,6,6$. For period 15 of $1/31$, $37$ survives while $11,7,13$ do not; for period 3 of $1/37$, the denominator cancels the $37$ and the block is $027$. The full-period-prime rule above is a special even-period scene of this exact valuation formula, not a law of all periods.

## 3. The prism

Let `a_0, ..., a_(m-1)` be one period of integers, read cyclically. For each
divisor `d` of `m` let

    c_d(j) = sum of e x mu(d/e) over the common divisors e of d and j,

which is the sum of `z^j` over the primitive `d`-th roots of unity `z` (a
Ramanujan sum; it is an integer). **Channel `d` at origin `o`** is

    C_d(o) = sum over j of c_d(j) a_(o+j).

For `m = 6` the four coefficient rows are `1 1 1 1 1 1`, `1 -1 1 -1 1 -1`,
`2 -1 -1 2 -1 -1`, `2 1 -1 -2 -1 1`. These are the four integer return
polynomials `A1, A2, A3, A6` of the author's prismatic normalization.

**3.1.** The channels sum to `m` times the value at the origin, each
annihilates every other, and each applied twice is `m` times itself.
*Proof.* Summing `z^j` over all `m`-th roots of unity gives `m` when `m`
divides `j` and 0 otherwise; the other two are the orthogonality of the same
sums. [engine selftest, every period up to 36]

**3.1a. Evaluate the channels from the shared phase sums.** For each divisor $e\mid m$, define $F_e(r)=\sum_{j\equiv r\pmod e}a_j$ over the actual $m$ occurrences. Substitute the integer Ramanujan formula into $C_d(o)$ and combine precisely those contributions whose shifts are divisible by $e$:

$$C_d(o)=\sum_{e\mid d}e\,\mu(d/e)F_e(o\bmod e).$$

The summands on the right are the very same phase sums for every origin and every compatible channel. It follows that $C_d$ has period dividing $d$, and evaluating every origin directly repeats work the arithmetic has already resolved. The implementation folds each divisor once, evaluates each channel on only its $d$ origins, and expands those values only when the full occurrence-indexed output is requested. No division or rounding is introduced; signed values and repeated subperiods satisfy the same identity.

**3.2. Silence is divisibility.** Channel `d` is zero at every origin exactly
when `Phi_d(x)` divides `A(x) = a_0 + a_1 x + ... + a_(m-1) x^(m-1)`, and then
the quotient has integer coefficients.
*Proof.* Since `z^m = 1`, `sum_j z^j a_(o+j) = z^(-o) A(z)`, so
`C_d(o) = sum over primitive z of z^(-o) A(z)`. If every `A(z)` is 0 the
channel is silent. Conversely, the equations `C_d(o) = 0` for `o = 0, ...,
phi(d) - 1` are a Vandermonde system in the distinct numbers `1/z`, which
forces every `A(z) = 0`. `Phi_d` is the minimal polynomial of each such `z`,
so it divides `A`; it is monic, so the quotient is integral. ∎
The same holds for the polynomial read in the other direction,
`a_0 x^(m-1) + ... + a_(m-1)`, because the primitive roots are closed under
inversion. That one is the *digit polynomial*: its value at `x = b` is the
block. [engine selftest: the fast test against every origin]

For binary `1/15 = 0.(0001)`, channel 4 reads twice the digit at each
position minus twice the digit two places away. Around the block its values
are `0, −2, 0, 2`. The first zero reports agreement of two opposite digits.
Silence would require that agreement at every position. Here the descending
digit polynomial is the constant 1, whose remainder on division by `x²+1`
is 1. Run `python3 prism.py scene 2 15` to see all four positions.

**3.3. A silent channel is a factor written in the digits.** If channel
`d > 1` of the digits of `1/n` in base `b` is silent, then `Phi_d(b)` divides
the block, and the division is visible without carrying: for `1/7`,

    x^5 + 4x^4 + 2x^3 + 8x^2 + 5x + 7 = (x^2 + x + 1)(x^3 + 3x^2 - 2x + 7).

At `x = 10` this gives `142857 = 111 x 1287` [11a]. The integer 142857 is
also divisible by 11. Dividing the displayed polynomial by `x + 1` leaves
its value at −1, namely +11. Channel 2 starts with a plus on the leading
digit and reads −11. Section 4 gives both sums in digit order [11b].

<a id="33a-separate-integral-carry-solutions-need-not-assemble-into-an-integral-cyclic-carry"></a>

**3.3a. Separate integral carry solutions need not assemble into an integral cyclic carry.** Write the raw-minus-displayed coefficient polynomial in descending place order as $D(X)$ and the cyclic carry polynomial as $C(X)$, with length m and radix b. The place relation $d_j=bc_j-c_{j+1}$ yields

$D(X)=(b-X)C(X)+c_0(X^m-1).$

On any channel $d\mid m$ an integral solution modulo $\Phi_d(X)$ exists exactly when $\Phi_d(b)\mid D(b)$. Necessity is evaluation at b. For sufficiency, if $D(b)=q\Phi_d(b)$, subtract $q\Phi_d(X)$; the result vanishes at b and hence divides by $b-X$ over the integers. Since $b-X$ has no root on the unit circle, that solution is unique over the rational channel space.

All channels separately admit integer solutions iff $L=\mathrm{lcm}_{d\mid m}\Phi_d(b)$ divides $D(b)$. One integer cyclic carry polynomial exists iff $Q=b^m-1=\prod_{d\mid m}\Phi_d(b)$ divides $D(b)$, by the same evaluation argument modulo $X^m-1$ (or by the [place recurrence](https://github.com/TheCosmicPattern/dossiers/blob/main/NUMERALS/NUM_11_REPTEND_CARRY_AND_RADIX_DILATION_DOSSIER.md#which-carries-can-be-recovered-from-a-closed-sequence)). There are exactly $Q/L$ classes modulo Q that pass every separate integral channel test, only one of which passes the joined test.

For $(b,m)=(10,6)$ the factors are 9, 11, 111 and 91. The least common multiple is 333333. Both $D(X)=333333$ and $D(X)=3(1+X+\cdots+X^5)$ require $c_0=1/3$. In the first case the five leading coefficients vanish and the carries grow tenfold through $100000/3$. In the second every carry is $1/3$. Tripling either permits integral carries. Only the second starts with six coefficients in the digit range.

### How many places can stay quiet?

[Which failures of the joint test cost the fewest changed digits?](https://github.com/TheCosmicPattern/prismatic-lens/issues/1) Keep all $m$ places, including leading zeros. In an ordinary word $0\le d_j<b$. A difference of two such words allows every integer $|d_j|<b$. Count the nonzero places. Write $J=Q/L$. If $J=1$ no discrepancy passes all separate tests while failing the joint test.

Otherwise the carries are forced. At each place $j$, $c_j$ equals the integer value of the block rotated to start there, divided by $Q$. This follows by telescoping $d_j=bc_j-c_{j+1}$ around the circle. Rotation multiplies the value by $b$ modulo $Q$, preserving both divisibility by $L$ and failure modulo $Q$. The digit bounds give $|c_j|\le1$, and equality would be integral. Thus $A_j=Jc_j$ is an integer with $0<|A_j|<J$.

**One zero.** A run of $s$ zeros is possible somewhere exactly when $b^s<J$. Necessity follows from $A_{j+s}=b^s A_j$. Conversely $L=(b^m-1)/J<b^{m-s}$ gives an ordinary word starting with that run. All six decimal positions above must participate.

**Which zeros together?** For each possible $A_0$ and at each place divide $bA_j=Jq+r$, $0<r<J$. Only two continuations can fit:

| Next scaled carry | Digit |
|---|---|
| $r$ | $q$ |
| $r-J$ | $q+1$ |

Keep just the permitted digits, and only positive carries for ordinary words. Impose any required zero or nonzero at its own position. Require the **actual starting carry** at the end. Telescoping gives $D(b)=A_0L$, so these paths give exactly the requested words, once each. At the same place, start and current carry the allowed suffixes coincide. Keep the least cost there, adding multiplicities on ties. The [program](../prism.py) prints one example. To recover all minimizing placements, branch on zero or nonzero at any unassigned place and keep every branch with the original minimum. No choice of a first place changes the minimum if the restrictions rotate with the word.

**Can signs help?** Suppose $J=b^k+1$ with $k\ge3$. Then $2k$ divides $m$, since $b^{2k}\equiv1$ modulo $J$ and no positive exponent at most $k$ works. An ordinary word starts with a scaled carry $a$ in $1,\ldots,b^k$. The first $2k$ digits represent $a(b^k-1)$ and repeat. Their two blocks represent $a-1$ and $b^k-a$, digitwise complements. Each pair needs a nonzero digit. Choosing only zeros and $b-1$ in the first block attains the minimum $m/2$ in exactly $2^k$ words.

For signed words the minimum is **$m/k$**. A run of $k$ zeros must start at $A=\pm1$, ending at $\pm b^k$. Take the positive case. The next $k$ steps from $J-b^i$ to $J-b^{i+1}$ for $i=0,\ldots,k-1$ each force digit $b-1$. Indeed any smaller digit puts the next carry at least $J$ in scaled units. Negate for the other case. Charge such a run to those $k$ nonzeros. Charge each shorter run to its next nonzero. The charges do not overlap. Each nonzero pays for at most $k-1$ zeros, with strict slack for the long run.

Equality therefore requires a nonzero every $k$ places. At the start and end of each such block the carries have magnitude less than $1/b^{k-1}$ because of the following zeros. They sum to an integer since $b^k\equiv-1$ modulo $J$. Thus they are opposites. Starting at $A=a$, the block ends in digit $a$, with $1\le |a|<b$. Conversely alternating these digits after $k-1$ zeros closes. There are exactly $k$ placements and $2k(b-1)$ signed words.

At eighteen binary places $Q=262143$, $L=29127$, $J=9$. Only six signed words attain six nonzeros, against eight ordinary words attaining nine. Any two of places 0, 1, 2 can stay quiet at the signed minimum. All three together force three active places next, leaving twelve places needing four more. Starting with `000111` and repeating `0 0 1 0 0 −1` twice attains seven. Move the third quiet place to 3 and six suffice again. [Checks 11-place and 11-cut](../verification/verify_lens.py).


### Can the carry counts recover the digits?

Take a nonconstant cyclic word of length $m$ in base $b$. At cut $i$ let $r_i$ be the fraction repeating from that digit, so $br_i=a_i+r_{i+1}$. Separately add each constant digit $d=1,\ldots,b-2$ at every place. Overflow at the cut means $r_i+d/(b-1)>1$. Equality would make the source word constant. Thus the count is

$$z_i=\lfloor(b-1)r_i\rfloor=\lfloor a_i+r_{i+1}-r_i\rfloor.$$

On a rise of counts the digit is $z_i$. On a fall it is $z_i+1$. **At a tie try both.** Write $a_i=z_i+e_i$ and $(b-1)r_i=z_i+q_i$. The required equations become

$$bq_i=z_{i+1}-z_i+(b-1)e_i+q_{i+1}.$$

The integer term is a digit, strictly between 0 and $b-1$ on an unequal edge. Conversely take the repeating fractions of these new digits as the $q_i$. They solve all the equations together. If any counts differ, all $0<q_i<1$, so the reconstructed word gives exactly the prescribed counts. With $h$ tied edges there are $2^h$ words. With $D$ descents, digit sum $\sum z_i+D+j$ occurs $\binom hj$ times.

For constant counts exclude the two constant choices. The remaining $2^m-2$ words all work. Binary has no interior additions. If constant source digit $a$ is allowed as well, $a+d=b-1$ permits either all top digits with no carry or all zeros with unit carries. The endpoint additions 0 and $b-1$ matter for the extreme sources. Fix the convention before counting them.

**Keep the counts but lose their order.** For `142857` the counts are `132756`. Keep just those six values, the six source digits and the complementary opposite positions. Opposite counts sum to eight since the fractions sum to one and neither lies on a ninth. Start at count 1 to display rotations once. Choose one member of each of the other two pairs, in either order, then append the opposites. Applying the descent rule leaves exactly `125874`, `142857` and `175824` with the required digits. Their fractions are $18/143,1/7,16/91$. Alternate digit sums are 13 and 14 in the first, 8 and 19 in both others. All three give [27-step tracks](../NOTE_reduction_tracks.md#which-clock-did-the-digits-determine) under different increments.

**A change hidden by pooling.** Move one unit from the second half of `124875` to the first. The sum stays 999 and the fraction increases by $1/1001$. Now the block is `125874`. Only additions 4 and 5 change the number of overflowing cuts, from 2 and 4 to 3 and 3. Adding these counts hides both changes. [7-backgrounds]

**When does a silent channel return?** Add the constant digit $d$ to `142857` with cyclic carrying, including the endpoint additions. Every raw opposite sum is $9+2d$. Let $c_i$ be the overflow at cut $i$ and $p_i=c_i+c_{i+3}$. The three printed sums are

$$9+2d-10p_i+p_{i+1}.$$

They agree exactly when the $p_i$ agree. Otherwise their successive differences would have to grow tenfold around a closed cycle. Thus channel 3 below is silent for additions 0, 1, 4, 5, 8 and 9. At 4 and 5 each pair carries once. At 9 all six places carry and the original print returns. At 0 none carry. Identical prints can have opposite answers at **every** cut.

**3.4. Which channels must vanish for complementary halves?** If `m` is even and
`a_j + a_(j+m/2) = b - 1` for every `j`, then channel `d` is silent for every
`d > 1` dividing `m/2`.
*Proof.* For `z^m = 1`, `sum_j a_(j+m/2) z^j = z^(m/2) A(z)`, so
`(1 + z^(m/2)) A(z) = (b - 1)(1 + z + ... + z^(m-1)) = 0` when `z` is not 1.
If the order of `z` divides `m/2` then `z^(m/2) = 1` and `2 A(z) = 0`. ∎
Channel 1 adds the digits. Each of the `m/2` complementary pairs contributes
`b−1`, so its value at every start is `(m/2)(b−1)`. At period two there is
no divisor `d > 1` of the half-period. For decimal `1/11 = 0.(09)`, channel
1 reads 9 and channel 2 alternates between −9 and 9. Neither vanishes.
At denominator two and odd radix `b`, the digit `(b−1)/2` repeats and is
its own complement. Here −1 and 1 coincide modulo two. The period has one
place, so the hypothesis of two halves does not hold.
**What does the silence recover?** Put `h=m/2` and write `s_j=a_j+a_(j+h)`
for the sums at opposite places. For each divisor `d` of `h`, the channel
coefficients repeat after `h` places. Adding the two contributions with the
same coefficient shows that channel `d` on the length-`h` word of sums has
exactly the values of channel `d` on the original word. By §3.1 those channels
add to `h s_j` at each place. Hence all channels `d>1` dividing `h` vanish
exactly when the opposite sums are constant. In that case their common value
is the digit sum divided by `h`. Conversely a constant word has zero on
each nonconstant channel by the root sum in §3.1.

This gives a test in both directions in every radix. The halves are
digitwise complements exactly when those channels vanish **and** the digit
sum is `h(b−1)`. For decimal `1/7` the opposite sums are 9, 9, 9.
For `1/39 = 0.(025641)` they are 6, 6, 6. Channel 3 vanishes in both.
Channel 1 distinguishes their common sums, reading 27 and 18 respectively.
The block 025641 also has a silent channel 2:
`25641 = (x+1)(x²+x+1)(2x+1)` at `x=10` [engine selftest].
At period two there are no nonconstant channels to test on the word of sums;
the digit sum alone settles complementation. [7-half-sums]

**3.5. For a prime modulus the top channel always sounds.** Let `p` be a
prime not dividing `b` and `m > 1` the period of `1/p`. Then channel `m` is
not silent.
*Proof.* For a proper divisor `e` of `m`, `p` does not divide `b^e - 1`,
hence not `Phi_e(b)`. So the power of `p` in `b^m - 1` is the power of `p` in
`Phi_m(b)`, which is at least one, and the block `(b^m - 1)/p` has one power
fewer. Thus `Phi_m(b)` does not divide the block, and by 3.3 the channel is
not silent. ∎
The same argument excludes any modulus `n` that has a prime factor `p` whose
own period is the full period `m` of `1/n`: then `p` divides `Phi_m(b)` and
no `Phi_e(b)` with `e` a proper divisor of `m`, so the block `(b^m - 1)/n`
holds a smaller power of `p` than `Phi_m(b)` does, and `Phi_m(b)` does not
divide it.

**3.5a. For a composite modulus the top channel is made of carries, and can
fall silent.** Let `n = n1 n2` with `n1`, `n2` above 1 and coprime, and
suppose neither `1/n1` nor `1/n2` has, in base `b`, the full period `m` of
`1/n`. Write `1/n = c1/n1 + c2/n2` modulo 1 and expand the two parts side by
side: at each position `j` the remainder of the whole is

    r_j / n = x_j / n1 + y_j / n2 - carry_j,

where `x_j`, `y_j` are the remainders of the two parts and `carry_j` is 1 when
the two fractions add up to one whole or more, and 0 otherwise. Then channel
`m` of the remainders is exactly `-n` times channel `m` of the carries.
*Proof.* The sequence `x_j` repeats with a period `m1` that properly divides
`m`. For a primitive `m`-th root of unity `z`, `z^(m1)` is not 1, so a
sequence of period `m1` summed against `z^j` over `m` positions is zero: the
sum equals itself times `z^(m1)`. The same holds for `y_j`. Multiplying the
displayed identity by `n z^j` and summing leaves `R(z) = -n C(z)`, where `C`
is the polynomial of the carries; 3.2 turns that into the statement about
channels. ∎
So the top channel is silent exactly when the carries are, and it happens:
`1/190` and `1/215` in base 7 and `1/665` in base 12, each of period 12, are
silent in channel 12. A search of bases 2, 3, 5, 6, 7, 10, 12 and every
modulus below 6000 found five such cases; the other two are `1/5425` in base
3 and `1/5921` in base 7. In each of the five no prime factor of the modulus
has the full period by itself, as the remark after 3.5 says must be so. The
twin: `1/407 = 1/(11 x 37)` in base 10 meets the same condition and its top
channel sounds. In base 10 there is no case below 40000: of the moduli there
coprime to 10 with period above 1, 8,001 have a prime factor of full period
and are excluded by that remark, and the other 7,996 were tested one by one.
[engine selftest: the identity for every such modulus up to 150 in every base
up to 12]

**3.6. Silence belongs to the walk.** Let `r_0 = 1, r_1, ...` be the
remainders of the long division of 1 by `n` in base `b`, and `a_0, a_1, ...`
the digits, so that `b r_j = a_j n + r_(j+1)`. For every divisor `d > 1` of
the period, channel `d` of the remainders is silent exactly when channel `d`
of the digits is.
*Proof.* Multiply the division step by `z^j` and sum over one period, for
`z^m = 1`. Since the remainders repeat, `sum_j r_(j+1) z^j = R(z)/z`, where
`R` is the polynomial of the remainders. So `(b - 1/z) R(z) = n A(z)`. As
`1/z` has absolute value 1 and `b >= 2`, the factor `b - 1/z` is not zero;
so `A(z) = 0` exactly when `R(z) = 0`, and 3.2 applies to both. ∎
For `1/7` the remainders are `1 3 2 6 4 5` and channel 3 gives
`2 - 3 - 2 + 12 - 4 - 5 = 0`. So a silent channel is a property of the order
in which the remainders are visited, the same order `action_side.py` reads as
a move. It does not depend on which numerals stand for the digits. Channel 1
is excluded for the reason the proof shows: at `z = 1` the identity reads
`(b - 1)` x (sum of remainders) `= n` x (sum of digits), and neither is zero.
[engine selftest]

**Corollary (base shear).** The remainders of `1/n` depend only on the base
modulo `n`. So for every `h >= 0` the expansion in base `b + h n` has the same
remainders, each digit is the old digit plus `h` times its remainder (from
`(b + h n) r_j = (a_j + h r_j) n + r_(j+1)`, and `a_j + h r_j` is below
`b + h n`), and the silent channels above 1 are the same. For `1/7`, base 17
gives `2 7 4 14 9 12 = 1 4 2 8 5 7 + 1 3 2 6 4 5`, and bases 3, 10, 17, 24 are
all silent in channel 3. The author's Relative Perspectives specification
states the same two things in its own setting: that periodic sums lose rank
whenever a cyclotomic polynomial divides, and that one pass in a sheared
base `b + m h` changes the readings linearly with no carrying. [engine
selftest]

**Corollary (the set of remainders is enough).** Let `b'` be `b^j` modulo
`n` with `j` coprime to the period `m`. Then `b'` visits the same remainders
in a different order, position `k` of the new walk being position `jk` of the
old, and the silent channels above 1 are the same.
*Proof.* The polynomial of the new walk at `z` is that of the old walk at
`z^i`, where `i j = 1` modulo `m`; and `z -> z^i` permutes the primitive
`d`-th roots of unity for each `d` dividing `m`. ∎
So for a prime `p`, which channels are silent is a property of `p` and of the
period alone. That is visible in the one open case below.

For a prime `p` whose expansion has full period, the silent channels are
exactly the divisors above 1 of `(p - 1)/2`. That they are silent is 3.4. That
no other channel is silent follows from the classical fact that a certain
character sum (a generalized Bernoulli number of an odd character) does not
vanish; it is not proved here, and is computed for every base up to 12 and
every such prime up to 150. When the period is not full, further channels can
fall silent: for `1/277` in base 10 the period is 69 and channel 3 is silent.
In base 10, 277 is the only prime below 30000 where this happens. The same
prime shows it in bases 3 (period 69, channel 3), 7 and 12 (period 138,
channel 6), as the corollary says it must for bases generating the same
remainders; and below 6000 the primes 73, 313 and 5581 each show it in more
than one of the bases 2, 3, 5, 6, 7, 12. What it says about those primes is
open here.

**3.7. The signature of a move.** Let a permutation of finitely many items
return after `m` steps. The rank of channel `d` on the items is
`phi(d)` times the number of cycles whose length `d` divides.
*Proof.* On one cycle of length `L` the move satisfies `x^L - 1`, the product
of `Phi_e` over `e` dividing `L`, each occurring once with dimension
`phi(e)`. ∎ [engine selftest: against the trace of the channel, six cycle
types]

The scaled channel reading also respects the actual cycle lengths: on a cycle of length $L\mid m$, the $m$-step channel is zero when $d\nmid L$; otherwise it is $m/L$ times the $L$-step channel. Indeed each primitive $d$-th root $z$ contributes the geometric sum $\sum_{j=0}^{m/L-1}z^{Lj}$, which is zero unless $z^L=1$, in which case it is $m/L$. The common return is therefore unnecessary for evaluating the local channels; it supplies only their common scale.

**3.8. The actual ambiguity of a digit window is a quotient reading.** For the attained remainder $r$ at any occurrence of the expansion, chaining the long-division equations over $w$ displayed digits gives

$$b^w r=nD_w+r',\qquad 0\le r'<n,\qquad D_w=\lfloor b^w r/n\rfloor.$$

Thus two occurrences share their $w$-digit reading exactly when they share that integer $D_w$ (leading zeroes are included in the stated width). If $N_w(q)$ counts the attained remainders in each quotient cell, the exact ordered unresolved-occurrence count is $\sum_q N_w(q)(N_w(q)-1)$. Each successive quotient refines those cells. When $b^w\ge n$, distinct integer remainders cannot share a quotient, so the computation terminates without enumerating every possible window or constructing the large entire repetend. The least *positive* width is the existing interface convention; a singleton occurrence already needs no distinguishing reading. Literal cyclic digit windows independently verify the quotient formula.

<a id="every-weighting"></a>

**3.9. What can every weighting miss?** Give equal digits the same real weight, with no other restriction. A channel is silent for *every* such choice exactly when it is silent on the indicator of each digit. Each indicator is an allowed choice and every weighting is their linear combination. One assignment can reveal all remaining channels together. Number the distinct labels from zero and give label $i$ weight $t^i$. For each remaining channel some position now has a nonzero polynomial in $t$. Only finitely many positive integers can be roots of any of those polynomials.

For $2h$ places with opposite digits summing to $b-1$, §3.4 says exactly when all nonconstant channels dividing $h$ stay silent. The transformed opposite sums must be constant. In binary every weighting is affine, so these zeros persist. For $h=1$ there are no such channels. A two-digit block of least period two has nonzero sum and difference.

For rational weights the circulant of cyclic shifts has full rank exactly when no channel is silent. Its eigenvalues are evaluations at roots of unity. One zero at a primitive root forces all its conjugates to vanish. Replacing each digit $x$ in `142857` by $280/x$ gives `280 70 140 35 56 40` with determinant $729\cdot405241535439$. This requires nonzero digits. For $1/p$ with $p>b$ even the first digit is zero. Squaring avoids division. It distinguishes different opposite products since the new sums are $(b-1)^2-2x(b-1-x)$. It restores full rank in all five examples in [13a](../verification/verify_lens.py).

**Try a sixth.** In base three $1/14=0.(001221)$. Squaring changes the three opposite sums from $(2,2,2)$ to $(4,4,2)$, restoring channel 3. Every digit occurs once on the even positions and once on the odd ones. Thus channel 2 remains silent under **every** assignment of weights to digits. A test for `00` in consecutive places succeeds just once. Its indicator has full rank because its cyclic shifts give all six unit vectors. No single-digit weighting can do this. [13a-window]

**3.10. Unbounded-order witness primes and prime-power lift decoupling.** For any integer base $b\ge2$ and any bound $M\ge1$, put $N=b\prod_{j=1}^M(b^j-1)+1$. Every prime divisor $q\mid N$ satisfies $N\equiv1\pmod b$ (hence $\gcd(b,q)=1$) and $N\equiv1\pmod{b^j-1}$ for every $1\le j\le M$ (hence $q\nmid b^j-1$). Therefore $\mathrm{ord}_q(b)>M$: discrete multiplicative periods grow without bound in every base. Alongside §2b, for any prime $p\nmid b$ and quotient $W=(b^{p-1}-1)/p$, the Fermat quotient $\omega=W\bmod p$ vanishes iff $p^2\mid(b^{p-1}-1)$ (base-$b$ Wieferich primes: $3,487$ in base $10$, $11$ in base $3$, none $\le500$ in base $2$), which holds iff $(Wx)(Wy)\equiv0\pmod{p^2}$ for all $x,y\in\mathbb{Z}$. [13b, 13b-twin]

<a id="311-three-axis-de-centering-mask-61-conservation-and-composite-terminal-kernel-k_n"></a>

<a id="which-subset"></a>

**3.11. Which symmetries survive a change of base, dimension or selected digits?**

* **Base de-centering (binary/hex Plane-A trap).** The exponent orbits $A=\{1,2,4\}$ and $B=\{3,5,6\}$ modulo seven are disjoint. Multiplication by $2^k$ preserves **both** orbits because $2^3=1$ modulo seven. Starting in $B$ stays in $B$. Multiplication by $10\equiv3$ exchanges them. In the binary cyclic chart the corresponding two codes with generators `0b1011` and `0b1101` intersect at the words $\{0,127\}$. Indeed the two distinct irreducible cubics have product $1+x+\cdots+x^6$, so a common word of degree below seven is zero or that product. This separates the residue sets from the spaces of words they describe. In [Rubicon](https://github.com/TheCosmicPattern/Rubicon#what-if-the-code-stays-the-same-and-the-rule-changes) the complementary question is how many rules can give one and the same space of words. [13d, 13d-twin]
* **When does the period use all nonzero residues?** For dimension $d$ take $m=2^d-1$, $u=(m-1)/2$ and radix $m+u$. Modulo $m$ this radix is the inverse of $-2$. For $d\ge3$ its order divides $2d$. No smaller exponent than $d$ can work, since $2^{d-1}+1<m$. At $d$ the power of $-2$ is $(-1)^d$, so the order is $d$ for even $d$ and $2d$ for odd $d$. The only way to reach $m-1$ is $2d=2^d-2$, giving $d=3$ since the right side grows faster from there. This recovers $(2^d,m,u,m+u,2d)=(8,7,3,10,6)$. At $d=4$ a cycle of length fourteen cannot even divide the unit group order eight. At $d=2$ the radix is 4 and the order modulo 3 is one. At $d=1$ there are no nonzero residues. [13d]
* **Which state does the carry preserve?** Write $s_i=[i\in S]$ for a subset of $0,\ldots,6$ and $q(i)=\lfloor10i/7\rfloor$. In column $j$ add $q(10^ji\bmod7)$ over $S$ to obtain $U_j$. Let $t=\sum_{i\in S}i$. Display $142857t$ modulo 999999 in six places, using six nines at $t=7,21$ and six zeros at $t=0,14$. The rotation formula in §3.3a gives the unique integral carries $U_j=d_j+10c_j-c_{j+1}$. The full raw total in each column is 27. Complementation sends $(S,U,d,c,z)$ to $(S^c,27-U,9-d,2-c,1-z)$ for $z=(s_0,s_1,s_2)$, since $t$ becomes $21-t$.

  At **mask 61**, $S=\{0,2,3,4,5\}$. The zero print and six carries of two give $U_j=18$. Cover the print. Mask 125 adds label 6, keeping the same carries and $z$ but printing `857142`. **Any one digit at a known place restores the print.** At that place the six rotations of `142857` have distinct digits, all different from the two constant prints 0 and 9.

  **Which subsets did we add?** For each $j$, $U_j+U_{j+3}$ gives nine times the number of selected nonzero labels. The three differences $U_j-U_{j+3}$ for $j=0,1,2$ are the product

  $$\begin{pmatrix}-7&-5&-1\\-1&7&-5\\-5&1&7\end{pmatrix}
  \begin{pmatrix}s_1-s_6\\s_2-s_5\\s_3-s_4\end{pmatrix}.$$

  The determinant is $-572$. Thus the raw columns recover exactly the three imbalances and that count. Each imbalance fixes a singleton or leaves a pair empty or full. If $e$ pairs are undecided and the count requires $f$ full, there are $2\binom ef$ choices, including free membership of zero. At 18 throughout, any two full pairs work. All six choices have the same display and carries. Adding $z$ resolves every subset since the first two pairs are now known and their removal leaves the last pair's size and imbalance.

  The carry string `222222` alone admits **twenty** masks. For a zero print we just found six. A nonconstant print has opposite sums 9, so five nonzero labels were selected. Omitting any one of the six from the full set leaves 18 plus the digits of its opposite. These twelve masks include both choices for zero. For six nines all nonzero labels are present, giving the final two.

  The same alphabet gives 14 sums $\Sigma=q(u)+q(v)$ on 42 ordered pairs $u\ne v$, with six pairs at 9. Only the excluded pair $(5,5)$ could give 14. Keeping $\Delta=q(v)-q(u)$ too recovers both digits by addition and subtraction and hence both labels. [13e, 13e-twin]
* **Composite terminal-kernel complement law ($K_N$).** For every base $b\ge2$, modulus $m\ge1$, depth $N\ge0$, and residue $0\le r<m$, set $W_N(r):=\lfloor b^N r/m\rfloor$ and terminal kernel $K_N:=\{r : m\mid b^N r\}$. Writing $b^N r = m W_N(r) + \rho_1$ and $b^N((m-r)\bmod m) = m W_N((-r)\bmod m) + \rho_2$ gives $m(W_N(r)+W_N((-r)\bmod m)) + (\rho_1+\rho_2) = m b^N$ for $r\ne0$, so $\rho_1+\rho_2=0$ iff $r\in K_N$ and $\rho_1+\rho_2=m$ otherwise. Hence universally

  $$W_N(r) + W_N((-r)\bmod m) \;=\; (b^N - 1)[r \ne 0] \;+\; [r \ne 0 \;\wedge\; m \mid b^N r].$$

  On prime moduli coprime to $b$, $K_N=\{0\}$ so the second indicator vanishes identically; on composite moduli sharing prime factors with $b$, every nonzero $r\in K_N$ carries an exact $+1$ terminal-kernel correction (e.g., $b=10, m=4, N=2, r=2 \implies 50+50=100=99+1$). [13f, 13f-twin]

## 4. A theorem that is not ours

For a prime `p = 3 (mod 4)`, `p > 3`, and a base `b` whose powers give every
non-zero remainder modulo `p`, write one period of `1/p` starting with the
first fractional digit. With a plus sign on that digit, the alternating sum
equals `−(b+1)h`, where `h` is the class number of the quadratic field of
discriminant `−p`. The cited Theorem 1.1 numbers digits from one and uses a minus on the first digit.
See K. Girstmair, [The digits of 1/p in connection with class number factors](https://doi.org/10.4064/aa-67-4-381-386), *Acta Arithmetica* 67 (1994), 381–386, [the signed formula in Theorem 1.1](https://www.sciencedirect.com/science/article/pii/S1071579725000152) and [Lewittes’ treatment](https://arxiv.org/abs/1502.04971).

At the printed start of `142857`, channel 2 is `1−4+2−8+5−7 = −11`.
The digit polynomial puts its constant coefficient at the other end. At
`x=−1` it gives `−1+4−2+8−5+7 = 11`, the remainder on division by
`x+1`. The catalogue rule uses the magnitude. Check 11d verifies the
signed sum in 176 combinations of seven bases with 64 distinct primes.
For decimal `1/23` the starting sum is `−33` and `h(−23)=3`.

## 4a. A relation the scan surfaced

**No fourth root forces even order.** Let `p` be an odd prime not dividing
`b`. If `x^4 = b` has no solution modulo `p`, then the order of `b` modulo `p`
is even.
*Proof.* Suppose the order `m` is odd. Then `b = b^(m+1) = (b^((m+1)/2))^2`,
so `b` is the square of `c = b^((m+1)/2)`. The order of `c` divides `m`, so it
is odd too, and the same step makes `c` a square. So `b` is a fourth power. ∎
So the catalogued lists "primes p such that x^4 = b has no solution" sit
inside the lists "primes for which the order of b is even", and never the
other way. What is left over is a sequence of its own: the primes for which
the order of `b` is even although `b` has a fourth root. In base 2 it begins
`113, 257, 281, 353, 577, 593, 617`; in base 10, `241, 641, 769, 809, 1009`.
`python3 prism.py residual half-turn no-fourth-root --base 2` prints it. [engine
selftest]

## 4b. How often does a half-turn coexist with a root?

Write the integer base `b ≥ 2` as `c^(2^m)` with positive nonsquare
`c`. Put `e = 1` if `c` is twice a square and zero otherwise. Among
primes the natural density of **even order with a 2^k-th root** for
`k ≥ 2` is

    k > m     2^(m+e) / (6 · 4^(k−1))
    k ≤ m     2^(−m) · (1 − 2^e/3).

For example at fourth roots the densities for 2, 4 and 16 are
1/12, 1/6 and 1/12. At 16 every prime away from 2 admits the root.
Moving one level up still leaves 1/12 in this case. Simply extending
the factor-of-four rule down the tower would miss that equality.

**Proof.** Omit the finitely many primes dividing 2b. Let
`t = v₂(p−1)`. In the cyclic multiplicative group modulo p, write
c as a generator raised to h. Even order requires `2^t ∤ 2^m h`.
Having the root requires `2^min(k,t) | 2^m h`. Thus
`t > max(k,m)`, and the exponent h must be divisible by
`2^max(k−m,0)` but not by `2^(t−m)`.

For `n ≥ 3` and `1 ≤ j ≤ n`, primes congruent to 1 modulo `2^n`
with a `2^j`-th root of c split completely in
`K(c^(1/2^j))`, where `K = Q(ζ_(2^n))`, and conversely. Indeed,
once the roots of unity split, one such root gives them all.
By the [complete splitting case of Chebotarev](https://people.csail.mit.edu/kuat/courses/decimal-expansions.pdf)
the density is the reciprocal of the field degree.

Here is the degree calculation. The units modulo `2^n` form
`C₂ × C_(2^(n−2))`, so K has exactly three quadratic subfields,
generated by i, √2 and √(−2). Thus √c belongs to K exactly when e=1.
The positive fourth root cannot belong to K. A prime valuation odd
on c forces its fourth root to have degree divisible by four
(take norms of the fourth power). The resulting real field omits
the imaginary conjugates, whereas every subfield of K is normal
over the rationals. Over K the automorphisms multiply the chosen
root by a subgroup of order d of the `2^j`-th roots of unity.
The d-th power is fixed. The square-root and fourth-root facts
therefore force `d = 2^(j−e)`. The total degree is `2^(n−1+j−e)`.

Subtract the splitting densities at n=t and n=t+1 with j unchanged.
For exact t this leaves `2^(e−t−j)`, or `2^(−t)` for j=0
(only the congruence). Subtract the forbidden upper divisibility
from the required lower one. For k>m the contribution is
`2^(m+e−t) (2^(−k) − 2^(−t))`. For k≤m it is
`2^(−t) − 2^(m+e−2t)`. Summing the geometric series over the
allowed t proves both formulas. The omitted tail t≥N lies inside
one congruence class of prime density `2^(1−N)`, which justifies
the infinite sum. ∎

## 4c. Order-census XOR mod-4 trichotomy for every finite abelian group

Let $G$ be any finite abelian group, write $T_G(k)$ for the number of elements of exact order $k$ in $G$, and let $X(G)=\bigoplus_{k\ge1} T_G(k)$ be the bitwise XOR across all orders. Decompose $G\cong P\times H$ with $P=\mathrm{Syl}_2(G)$ and $|H|$ odd. [13c, 13c-twin]

**Theorem.**
1. If $|G|$ is odd ($|P|=1$), then $X(G)\equiv1\pmod2$ (so $X(G)\ne0$).
2. If $P\cong C_2$ ($v_2(|G|)=1$), then $T_G(2d)=T_G(d)$ for every odd $d\mid|H|$, so $X(G)=0$ identically.
3. If $|P|\ge4$ ($v_2(|G|)\ge2$), then $X(G)\equiv2\pmod4$ (so $X(G)\ne0$ unconditionally).

In particular, **$X(G)=0$ if and only if $\mathrm{Syl}_2(G)\cong C_2$** for every finite abelian group $G$ (including all unit groups $(\mathbb{Z}/n\mathbb{Z})^\times$).

*Proof.* For any $k\ge3$, elements of exact order $k$ partition into disjoint inverse pairs $\{g,g^{-1}\}$ with $g\ne g^{-1}$, so $T_G(k)$ is even while $T_G(1)=1$. When $|G|$ is odd there are no elements of order $2$, leaving $X(G)\equiv T_G(1)=1\pmod2$.

When $P\cong C_2=\langle\tau\rangle$, multiplying by $\tau$ gives a bijection between elements of odd order $d$ in $1\times H$ and elements of order $2d$ in $\tau\times H$; hence $T_G(2d)=T_G(d)$ for every odd $d\mid|H|$ and every term cancels in the XOR, giving $X(G)=0$.

When $|P|\ge4$, write $T_G(2^j d)=T_P(2^j)\,T_H(d)$ for $j\ge0$ and odd $d\mid|H|$. For every odd $d>1$, $T_H(d)=2m$ is even.
* If $P\cong C_{2^a}$ ($a\ge2$), then $T_P(1)=1$, $T_P(2)=1$, $T_P(4)=2$, and $T_P(2^j)=2^{j-1}\equiv0\pmod4$ for $j\ge3$. For each odd $d>1$, $T_G(d)=T_G(2d)$ cancel and $T_G(2^j d)\equiv0\pmod4$ for $j\ge2$; at $d=1$, $1\oplus1\oplus2=2\pmod4$, so $X(G)\equiv2\pmod4$.
* If $P$ has rank $r\ge2$, then $T_P(1)=1$, $T_P(2)=2^r-1\equiv3\pmod4$, and every $T_P(2^j)$ for $j\ge2$ is a multiple of $4$ (for $j=2$, $|P[2]|=2^r$ is divisible by $4$ and $|P[4]|$ is divisible by $4$—in fact $8$ whenever any element of order $4$ exists; for $j\ge3$, each cyclic subgroup of order $2^j$ contributes $\varphi(2^j)=2^{j-1}\equiv0\pmod4$). For each odd $d>1$, $T_H(d)=2m$ and $(2^r-1)(2m)$ agree modulo $4$, so their XOR is $0\pmod4$; at $d=1$, $1\oplus(2^r-1)\equiv1\oplus3=2\pmod4$, yielding $X(G)\equiv2\pmod4$. ∎

## 5. What is counted, not proved

The [action table](../action_side.py) counts the cycles on fifteen words, fifteen checks, twenty-eight forms and their joint occurrences. Conjugating a six-cycle merely permutes the six underlying labels, so all such cycles yield `1 : 4 : 2 : 8`. These counts cannot recover the decimal order. The [four continuations](../README.md#the-other-side-the-same-prism-on-a-move) preserve the choices that give `5, 7`. In [two relabelings together](../CHECKED.md#what-can-two-relabelings-tell-us-together), restoring the positions of six common planes recovers a matching.
