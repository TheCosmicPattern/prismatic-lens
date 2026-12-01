# The length of a reduction track is a digit sum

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

**At the last addition the track lands on a remainder.** It reaches `b · r_i`, and dividing out every factor `b` gives `r_i` with any further factors `b` removed. If `b` divides `r_i`, that is exactly the case `d_{i−1} = 0`: the backward step from `r_i` then reads `r_{i−1} = r_i / b`, with no addition at all. So dividing out more than one factor `b` passes over digits that are zero, each costing no steps, and lands on the first earlier remainder whose digit is not zero.

So the track from `r_{i+1}` takes `d_i` steps to pass digit `d_i`, and zero steps to pass a zero digit. Starting from `r_0 = r_m = 1` and going once backwards round the whole period, it passes every digit once and returns to `r_0 = 1`. The number of steps is `d_0 + d_1 + … + d_{m−1}`. ∎

Two remarks. The track's values are not all remainders: between remainders it holds the partial sums `r_{i+1} + j·x`, which can exceed `x` (the 8 and the 11 above). And the track is periodic from its first value, with nothing before the cycle, because it runs along a cycle of remainders.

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
