# The length of a reduction track is a digit sum

> **Navigation:** [`TheCosmicPattern`](https://github.com/TheCosmicPattern/TheCosmicPattern) › [`prismatic-lens`](README.md) › **`NOTE_reduction_tracks.md`** · [Proofs](proof/PROOF.md) · [Verification Record](CHECKED.md)

A short result this program led to, with its proof. It concerns two sequences in the OEIS, A179382 and A179787, and every base beyond them.

## Statement

Fix a base `b ≥ 2` and an integer `x ≥ 2` with no factor in common with `b`. Start at 1 and repeat one step: **add `x`, then divide out every factor `b`.**

> The values return to 1, and the number of steps it takes is the sum of the digits of the repeating block of `1/x` written in base `b`.

Example, `b = 3`, `x = 7`. The track is `1 → 8 → 5 → 4 → 11 → 2 → 1`: six steps. In base 3, `1/7 = 0.010212 010212 …`, and `0 + 1 + 0 + 2 + 1 + 2 = 6`.

```bash
python3 prism.py diverge digit-sum reduction-track --base 3
```

## Proof

Write the long division of `1/x` in base `b`. With `r_0 = 1`, each step is

    b · r_i = d_i · x + r_{i+1},        0 ≤ d_i < b,   1 ≤ r_i < x,

where `d_i` is the `i`-th digit and `r_i` the `i`-th remainder. Because `x` and `b` share no factor the remainders are periodic from the start: `r_m = r_0 = 1`, where `m` is the period.

Read a step backwards. It says

    r_i = (r_{i+1} + d_i · x) / b.

So from `r_{i+1}`, adding `x` exactly `d_i` times gives `b · r_i`.

**Nothing is divided out before the last of those additions.** For `0 < j < d_i`,

    r_{i+1} + j·x  =  b·r_i − (d_i − j)·x,

and `b` does not divide `(d_i − j)·x`, since `0 < d_i − j < b` and `x` shares no factor with `b`. So `b` does not divide `r_{i+1} + j·x`, and the track simply holds that value.

**Which digit gets skipped?** At the last addition for $d_i>0$ we reach $br_i$. Divide by $b$. If $b$ divides $r_i$ as well, then $d_{i-1}=0$, and conversely, by the preceding long-division equation and coprimality. Each further division therefore crosses one zero digit at no extra step. The track stops at a remainder whose **preceding** digit is positive. Its own digit can be zero. In base three the last step from 2 adds 7. Dividing 9 twice lands at 1, where the first digit of $1/7$ is zero.

Starting at $r_m=r_0=1$, one backward circuit returns to 1 after $\sum_i d_i$ additions. No earlier return occurs. The remainders are distinct within one period. An intermediate sum with at least one addition and no division exceeds $x$, as do 8 and 11 in the example. ∎

## All starting values: classify the basins, not just the orbit of 1

Let b and x be as above, but start from **any** positive integer y. Use representatives 1,...,x for residues modulo x (x represents zero). Multiplication by b permutes these representatives. Every orbit O of that permutation gives exactly one positive reduction-track cycle; every starting y enters the cycle of the orbit containing y mod x. Its exact period is the sum of the long-division digits around O, where b r = d x + r' and r' is the representative in 1,...,x.

Proof: choose any representative r in O not divisible by b. Such an r exists because iterating predecessor divisions through representatives all divisible by b would strictly decrease positive integers forever. Run the long-division orbit backwards. The proof above holds unchanged: each positive digit d accounts for d additions, and a chain of zero digits costs none. The intermediate states r'+j x for j≥1 before the final division exceed x. Their underlying residue identifies r' uniquely; different j give distinct states. Hence no premature return to the chosen representative is possible. All b-free representatives of O occur on the resulting simple cycle.

For a $b$-free starting value $y > x$, there is a unique $j \in \{1, \ldots, b-1\}$ such that $b$ divides $y + j x$. The track performs those $j$ additions (no earlier division), then divides by at least $b$; the new value $y'$ satisfies

$$y' \le \frac{y + (b - 1)x}{b} = x + \frac{y - x}{b}.$$

The positive integer excess over $x$ therefore eventually disappears, so the track reaches a $b$-free representative at most $x$. A starting value divisible by $b$ needs only the initial track step to become $b$-free. Throughout, addition of $x$ and division by a power of $b$ preserve membership in the same modular orbit because $b$ is invertible modulo $x$. This proves both entry into the cycle and the impossibility of moving to another basin. The zero-residue orbit has digit $b - 1$ and the cycle $x, 2x, \ldots, (b - 1)x$.

Consequently the number of cycles is

$$\sum_{d \mid x} \frac{\varphi(x/d)}{\mathrm{ord}_{x/d}(b)},$$

with $\varphi(1) = \mathrm{ord}_1(b) = 1$. Indeed each gcd class $\gcd(r, x) = d$ is carried to the units modulo $x/d$, whose multiplication orbits all have the order of $b$ as their length. The actual track period is generally different from the multiplication orbit length.

This is an all-starting-value closure of the *add-and-reduce* system. The decreasing excess after each division, not the finite residue orbit alone, proves eventual arrival. For x=7,b=3 the two residue orbits are {1,2,3,4,5,6} and {7}, with track periods 6 and 2. It is an exact contrasting scene for [Collatz](https://github.com/TheCosmicPattern/collatz/blob/main/COLLATZ_COMBINED_CLOSURE.md): its odd step multiplies the actual value, and the same decreasing-excess argument no longer follows. The arithmetic of an attained return can therefore be supplied without pretending the two dynamics are conjugate.

For base 3 and increment 7, start at 7 instead of 1. Its track is
`7 → 14 → 7`. In Python, `track_scene(7, 3, 7)["cycle"]` returns
`[7, 14]`. The original `track(7, 3)` follows the six-step cycle from 1.
The [account replay](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/b6264dd885945974d82002737ecc28fe93a8486c/tools/check_relational_returns.py#L130-L229)
also follows starts outside both cycles and compares their eventual cycles
with the sets of integers predicted below.


The orbit also determines **every cyclic integer**, not just the cycle length. For each representative $t\in\{1,\ldots,x\}$ let $d(t)$ be the unique integer in $[0,b-1]$ such that $t+d(t)x$ is divisible by $b$. Then the cycle of orbit $O$ consists exactly of
$$\{t+jx:t\in O,\ 0\le j<d(t)\}.$$
Indeed $d(t)$ is the digit of the unique predecessor of $t$ under multiplication by $b$. A positive digit traverses just these consecutive positions before division; a zero digit supplies no position, and the further divisions skip its representative. Distinct representatives cannot name the same integer. Thus the period is also $(b-1)\sum_{t\in O}t/x$ (sum the original long-division equations around the orbit). Summing over all orbits, the number of cyclic positive integers is exactly $(b-1)(x+1)/2$, even when the individual periods differ. For $x=7,b=2$, orbits $\{1,2,4\},\{3,5,6\},\{7\}$ have periods 1, 2, 1; the cyclic integers are $1,3,5,7$. Given any positive $y=t+jx$, the membership reading $j<d(t)$ now decides immediately whether it is cyclic. This is stronger than locating its eventual basin and does not require running the trajectory. The formula uses the actual add-and-reduce operation, including its zero-digit passages and its coprime hypothesis.

### Which clock did the digits determine?

The [carry counts with their order removed](proof/PROOF.md#can-the-carry-counts-recover-the-digits) leave three decimal blocks. Use the reduced fraction of each. Set the increment to its denominator and start at its numerator. In Python compare `track_scene(143,10,18)`, `track_scene(7,10,1)` and `track_scene(91,10,16)`. Each numerator is already on its cycle. The periods are all 27. The waits between divisions are the same six positive digits in three different cyclic orders. The track reads them backwards. A zero digit would let a further division happen at the same step. Reduce a repeated block to its least period before charging the additions.

## When the base and increment share factors

The coprime assumption is not needed to decide the fate of every positive start. For arbitrary $b\ge2,x\ge1$, put $g=\gcd(b,x)$ and let $h$ be the product of the full prime powers in $x$ whose primes divide $b$. Write $a=x/h$, so $\gcd(a,b)=1$. The actual rule is still add $x$ and divide out every factor $b$; dividing out $h$ is not a new step of the rule.

After one step every state is b-free. From such a state $y$, the next division exists exactly when $g\mid y$ (solve $y+jx=0\bmod b$). If it does not, *all* subsequent states are $y+jx$: the trajectory diverges by addition alone. If it does, there is a first positive $j<b/g$ realizing the division. The next b-free state after it is at most $(y+(b-1)x)/b=x+(y-x)/b$. Thus either the trajectory encounters an escaping state, or the division states reach $1\le y\le x$ in finitely many divisions. Every further division state remains in that finite interval. Within it, following the actual first-division equation until escape or recurrence decides the outcome exactly. There is no third unbounded nonescaping outcome.

The cyclic states also admit a closed classification without tracing the larger scene. In every cycle, $\gcd(y,x)$ is constant: adding $x$ preserves that divisor, and dividing by powers of $b$ can only decrease it. Every cycle has at least one division. For each prime $p$ common to base and increment, if $\nu_p(y)<\nu_p(x)$ then additions preserve $\nu_p(y)$ until a division decreases it, contradicting the constant divisor. Hence every cyclic state is divisible by $h$.

Normalize such a cycle by $h$. For any normalized state $z$, write $z+a=b^e z'$ with $b\nmid z'$. The original step agrees with $h z'$ exactly when $b\nmid h z'$; otherwise it performs further divisions. Every original cyclic state is divisible by $h$ and b-free, so its normalized orbit is a cycle of the coprime scene with increment $a$. Conversely every coprime cycle for $a$ whose cyclic integers $z$ all satisfy $b\nmid hz$ yields exactly one original cycle, consisting of the integers $hz$. This criterion applies also at $a=1$, where the coprime cycle is $1,\ldots,b-1$. The previously proved residue-orbit formula lists each entire candidate cycle in the smaller scene; retaining just one admissible state would not suffice.

For $b=4,x=6$ we have $h=2,a=3$. The coprime cycles are $(1)$ and $(2,5)$ and $(3,6,9)$; only $(1)$ survives scaling by 2 since the other two cycles each contain an even state. Thus the only original cycle is the fixed value 2, while every other start either enters it or eventually adds 6 without division. For $b=4,x=2$, the coprime cycle $(1,2,3)$ contains 2, which cannot be scaled to a b-free state; there are no cycles at all, so every positive start eventually adds 2 forever. Common factors are therefore active conditions, not a nuisance to discard by selecting a base.

This complements the [common-divisor law throughout positive odd-offset Collatz trajectories](https://github.com/TheCosmicPattern/collatz/blob/main/COLLATZ_COMBINED_CLOSURE.md#what-does-the-changing-common-divisor-discern-throughout-an-orbit): there the divisor can increase by powers of 3; here it can decrease at division, and the contraction or escape calculation actually closes the full trajectory classification. These are different operations with their own divisibility conditions.

The prefix tells how a start reaches its cycle. For `track_scene(6, 4, 26)`
the prefix is `[26]` and the cycle is `[2]`. Starting at 6 instead leaves
the prefix `[6]` and an escape at 3. Every later sum is odd.

The same replay takes each base from 2 through 12 and each increment from
1 through 80. It follows individual additions and divisions from every
positive start through $\max(3,b)x$, which includes every candidate cyclic
integer. For coprime increments $x\ge2$ it finds all 3,682 predicted cycles.
For increments sharing a factor with the base it finds 83 cycles. Through
$3x$, 44,016 starts in those shared-factor cases escape. For each start in
that range the replay independently jumps to the next divisible sum and
checks which cycle it reaches or why further division is impossible.
The argument above establishes the classification outside the tested range.

## What was already known, and what was not found

Read from the OEIS export of 17 October 2026.

- **Base 2.** A179382 is this track's length for odd `x = 2n − 1`. Its entry carries the formula `a(n) = A000120(A165781(n−1))`, added on 28 May 2026 by Ridouane Oudra, which is the statement above for `b = 2`: the binary weight of the repeating block. The entry also links a closed form on MathOverflow (Max Alekseyev, 2026). So for base 2 this is known.
- **Base 3.** A179787 is this track's length for `x` not divisible by 3. Its entry, as exported, has **no formula line at all**, and no comment relating it to the digits of `1/x`. Its last comment says similar reductions can be defined for other bases.
- **Other bases.** The digit-sum sequences for bases 5, 6, 7, 10 and 12, indexed as here, are not in that export under this program's search.

So the statement for base 3, and the general statement with this proof, were not found in the export. That is a statement about one dated export and one search. The live catalogue and the literature were not consulted, and a result this elementary may well be written down somewhere.

## How it was found

Not by looking for it. `prism` generates a sequence from each of its rules and lays it beside the catalogue. The rule "sum of the digits of the repeating block" came back agreeing, on every term the catalogue lists, with two sequences defined by an iterated process that mentions no digits. The agreement was then tested without the catalogue for every `x` up to 4000 in bases 2, 3, 5 and 7 (11,292 cases, no exception), and the proof above followed from writing one long-division step backwards.

## Checked

`python3 prism.py selftest` asserts the equality for every base from 2 to 12 and every coprime `x` up to 400, the worked example above, and that the length is the digit sum and not the period (for `1/7` in base 10 the track has 27 steps and the period is 6).
