# From the first version to this one

The first version of this work was a short repository about one number,
142857, and one reading of it. This page goes through what it said, statement
by statement, and records what became of each: kept, strengthened, corrected,
or bounded. Nothing it said has been dropped without a line here. The tags in
brackets are the items of `verification/verify_lens.py` that assert the
statement and its failing twin.

| the first version said | now | why |
| :--- | :--- | :--- |
| `142857 = 3^3 x 11 x 13 x 37`, and with `n = 7`, `k = 4`, `r = 3` (the length, data bits and check bits of the Hamming code) and base `10 = n + r`, the four blocks are `r^3`, `n + k`, `2n - 1`, `2^k + n r`. | **Kept.** [1, 2] | Exact arithmetic. |
| The blocks come from `10^6 - 1 = Phi_1 Phi_2 Phi_3 Phi_6 = 9 x 11 x 111 x 91 = r^2 x (n+k) x r(2^k+nr) x n(2n-1)`. | **Kept.** [3] | Exact arithmetic. |
| Three conditions single out `r = 3`: `2^(r-1) = r + 1`; `n(n - 2r) = r^2 - r + 1`; a prime `r` dividing `Phi_3(b)` divides 3. Stated for the `r` with `2^r - 1` prime and `b` a primitive root. | **Strengthened.** [4a to 4d] | As full equalities each of `Phi_2`, `Phi_3`, `Phi_6` and the whole factorization holds at `r = 3` alone, for every positive integer `r`, with no primality assumed (`proof/PROOF.md`, Theorem 1). `Phi_1(b) = r^2` also holds at `r = 1` and `2`. The old third condition, on its own, has a composite solution, `r = 57`. |
| The other members of the family fail. | **Kept, with their scenes stated.** [5, 5-scene, 5-twin] | `r = 2` has period 2, so it has no `Phi_3` or `Phi_6` for the conditions to be about; `r = 5` has period 3 in base 36, so no cyclic number; `r = 7` has one and no identity. |
| A null test: the cyclic numbers of `1/17`, `1/19`, `1/23`, `1/29`, `1/47`, and `1/31`, do not read in the scaffold. | **Corrected, then kept.** [6a, 6b, 6c, 6-twin] | The first verifier tested 142857 under one rule and the others under another, and where a comparison would have failed it printed a warning and passed. Now one rule is applied to all. The five factorizations are confirmed prime by prime. `1/31` has period 15, not 30: it has no cyclic number. And the rule is shown able to pass something else: fourteen numbers between 100000 and 200000 read in the scaffold, `111111` among them. The reading is rare. It is not unique to 142857. |
| `142 + 857 = 999`; `857 - 142 = 715 = 5 x 11 x 13`; the 5 is half the base. | **Kept, and the 5 explained.** [7a to 7d] | In any base, when the halves are complements the difference is `(n - 2) Q` with `Q = (b^(m/2) + 1)/n` (Theorem 2). The 5 is `n - 2`. It equals `b/2` only at `r = 3`. |
| `1/7 - 142/999 = 5/6993`. | **Kept; the same 5.** [7b] | `(n - 2)/(n (b^(m/2) - 1))`, by the same theorem. |
| The digits sum to 27 and multiply to 2240. | **Kept, bounded.** [8, 8-twin] | `27 = r^3`. The sum 27 is shared by `1/13`; the digit set is not. |
| Cyclic numbers with period divisible by 6 inherit `3, 7, 11, 13, 37`; the others keep only 3 and 11. | **Kept as computed; the reason corrected.** [9, 9-why] | `10^6 - 1` divides `10^m - 1` when 6 divides `m`. The first verifier's stated reason for the 11 ("1 and 2 divide every positive integer") is false; the reason is that the period `p - 1` of a cyclic number is even. `1/37` has period 3 and its block is not divisible by 11. |
| The method: take one object, measure it three ways (as a rotation, as a fraction, as a factorization), and route each measurement through the others. | **Kept as a description of how the finding was made**, not as a claim. | It is what `scene` now does for any base and modulus: period, block, spectrum and digits side by side. |
| A verifier needing a third-party package. | **Replaced.** | `verification/verify_lens.py`: standard library only, every statement an assertion, every assertion followed by the nearest case in which it is false. |
| Three draft write-ups its own ignore file marked as not for the public repository, and personal details in several files. | **Not carried over.** | |

## What is new

| | where | status |
| :--- | :--- | :--- |
| The prism: one integer channel for each divisor of the period, applied to the digits at every position. The same divisors index the cyclotomic factors of `b^m - 1`. | `prism.py`, `proof/PROOF.md` section 3 | proved |
| A silent channel is a cyclotomic factor written in the digits with no carrying: `142857 = (x^2+x+1)(x^3+3x^2-2x+7)` at `x = 10`. | [11a, 11b, 11c] | proved |
| Complementary halves silence every channel dividing half the period; silence also occurs without them (`1/39`). | engine selftest | proved; the exceptions are listed by the rule `hidden-silence` |
| For a prime modulus the top channel always sounds. For a composite one whose parts each have a shorter period, the top channel is minus `n` times the carries between the parts, and can be silent (`1/190`, base 7). | `proof/PROOF.md` 3.5, 3.5a | proved. This was recorded as open at the first push of this version and settled the same day by a search that found the cases and an argument that explains them |
| Channel 2 of `1/7` is `11 x 1`: the factor 11 of 142857 times the class number of `-7`. | [11d, 11-twin] | a theorem of Girstmair, checked here for 176 primes in seven bases |
| The action side: the remainder order `1 3 2 6 4 5` as a move, its prism signatures on seven kinds of object, and `1 : 4 : 2 : 8`. | `action_side.py`, [12a to 12-twin] | exhaustive finite count, with its limit stated: every six-step cycle gives the same four numbers, and the continuation to 5, 7 is one of four |
| Sequences generated from the channels, each confronted with a local copy of the OEIS. | `python3 prism.py scan` | see the front page for what a verdict does and does not mean |
| The scan's discards filled. Long lists fetched from oeis.org only where listed terms run out (`--fetch`); the residual where a rule and its look-alike part, kept and looked up (`residual`), with the one-sidedness proved; an index addressed by content, built in two passes with no stored pointers, that looks up every position (`where`). The fingerprint's composition law and the two-pass layout are the author's mathematics of addressing by content, from the kernels and the plugin. | `prism.py`: `fetched_terms`, `residual`, `fingerprint`, `build_index`, `index_lookup`, `where`; `proof/PROOF.md` 4a | third pass: 51 agree, 81 absent, 1 constant, none tied or undecided |
| The scan's verdicts rebuilt. The first pass left 26 of 126 unsettled and one of its 46 agreements was false. Four tests now decide every verdict: lining up from the start, agreement weighed by what it says, ties between rules, and constant rules; and candidates can be compared against long term lists (`--entries`). A sibling rule, `period-coprime`, meets the catalogue's own convention. | `prism.py`: `confront`, `verdict`, `says_little`, `mark_ties`, `long_terms`; engine selftest | second pass: 50 agree, 80 absent, 2 tied, 1 constant, none undecided, on the June copy; the rerun on the October export with long lists is owed |
| The length of a reduction track is the digit sum of the block. | `NOTE_reduction_tracks.md` | proved |
| The digits and the remainders have the same silent channels; the channels on the steps between digits carry no channel 1. | `proof/PROOF.md` 3.6; engine selftest | proved; tested |
| Base shear: in base `b + h n` each digit is the old digit plus `h` times its remainder, and the silent channels are unchanged. | `proof/PROOF.md` 3.6, corollary; engine selftest | proved; the author's Relative Perspectives specification states the divisibility law and the sheared base in its own setting |
| The five lines of fifteen words come from sorting pairs of remainders by their ratio modulo 7. | `action_side.py selftest` | exhaustive finite count, from the author's note of 2 September 2026 |
| The counterfield: the digits 1/7 never shows, `0 3 6 9`, are closed under the same complement as the ones it shows (`3-6`, `0-9` beside `1-8`, `4-5`, `2-7`), and are the multiples of 3. | engine selftest | the closure holds whenever the halves are complements (the shown digits are closed, so the rest are); "multiples of 3" is a fact about 1/7 with its twin at 1/13. From the author's note of 3 September 2026 on the two rows `142857` and `3069` |
