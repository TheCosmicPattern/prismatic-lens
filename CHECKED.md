# What was checked, and how

Checked on `2026-12-01`, Python 3.9.6, against the OEIS export dated 17 October 2026 (400,379 sequences). Each line is a claim, the command that produces it, and what was worked by hand beyond the command passing.

## The lens

| claim | command | by hand |
| :--- | :--- | :--- |
| The `scene 10 7` block | `python3 prism.py scene 10 7` | `9 × 11 × 111 × 91 = 999999`; `999999 / 7 = 142857`; `91 = 7 × 13` is the only factor holding a 7; `10^3 = 142 × 7 + 6`, and 6 is `-1` modulo 7; `142 + 857 = 999`. |
| Channels of 1 4 2 8 5 7 | the same | Channel 1: `1+4+2+8+5+7 = 27`. Channel 2 at the first position: `1−4+2−8+5−7 = −11`. Channel 3: `2·1−4−2+2·8−5−7 = 0`. Channel 6: `2·1+4−2−2·8−5+7 = −10`. Sum `27−11+0−10 = 6 = 6 × 1`. |
| `142857 = (x²+x+1)(x³+3x²−2x+7)` at `x = 10` | `python3 verification/verify_lens.py` [11a] | Multiplied out term by term: `x⁵+3x⁴−2x³+7x²`, `+x⁴+3x³−2x²+7x`, `+x³+3x²−2x+7`; sum `x⁵+4x⁴+2x³+8x²+5x+7`. `1000+300−20+7 = 1287 = 9 × 11 × 13`; `1287 × 111 = 142857`. |
| `25641 = (x+1)(x²+x+1)(2x+1)` at `x = 10` | `python3 prism.py scene 10 39` | `(x+1)(x²+x+1) = x³+2x²+2x+1`; times `2x+1` gives `2x⁴+5x³+6x²+4x+1`. `1/39 = 0.025641…`; `10^3 = 25 (mod 39)`, not `-1`. |
| Theorem 1, the five identities | `verification/verify_lens.py` [4a–4d] | Each proof in `proof/PROOF.md` was re-derived line by line after writing: the three small cases of each item evaluated by hand (`r = 1`: `n=1, k=0, b=2`; `r = 2`: `3, 1, 5`; `r = 3`: `7, 4, 10`), inequality (B) at `r = 4` (`k = 11`), the exponent count in item 5 (`3r/2 + (r+1) + (r+1) + (n−r+1) = n + 5r/2 + 3`), and `(r−1)·15 ≥ 9r/2 + 3`. The run covers `r = 1 … 12` in exact integers, including `b^(n−1)` at `r = 12` (a number of about 14,800 digits). |
| The old third condition has a composite solution | [4-twin] | `57 = 3 × 19`; the program finds `2^114 − 2^57 + 1` divisible by 57. Not re-done by hand. |
| Theorem 2, the halves | [7a–7d] | `Q = 1001/7 = 143`; `143 − 1 = 142`; `1000 − 143 = 857`; `857 − 142 = 715 = 5 × 143`; `999 − 7 × 142 = 5`. For 13: `Q = 77`, `076` and `923`, `847 = 11 × 77`. |
| One rule for every cyclic number; fourteen numbers pass | [6a, 6b, 6c, 6-twin] | The five listed factorizations are multiplied back by the program and each factor tested for primality. `1/31`: `10^15 = 1 (mod 31)` checked by the program; its period is 15. The fourteen passing numbers were printed and read; `111111 = 3 × 7 × 11 × 13 × 37`. |
| Channel 2 is `(base+1) ×` class number | [11d, 11-twin]; `python3 prism.py diverge alternating-sum class-number --base 10 --terms 150` | `h(−7) = 1`, `h(−23) = 3`, `h(−47) = 5`, `h(−71) = 7` are the textbook values and the direct count of reduced forms returns them. `1/23`: alternating sum `−33`. The Acta Arithmetica reference (vol. 67 no. 4, 1994, pp. 381–386) was confirmed against the publisher's listing. Neither of Girstmair's papers was read in this pass; the statement is as it is commonly quoted, and is checked numerically, not proved, here. |
| The action-side table | `python3 action_side.py`; `python3 action_side.py selftest` | The linear map was derived by hand from the move: pair `{1,2}` goes to `{3,6}`, `0010 XOR 1111 = 1101`; `{1,3} → {3,2}`, `0011`; `{1,4} → {3,5}`, `1010`; `{1,5} → {3,1}`, `0010`. The seven signatures were recomputed from the cycle counts by the rule of PROOF §3.7: words `3, 2, 6, 4` from one 3-cycle and two 6-cycles; contacts `19, 16, 2×19, 2×16`; sections `20, 20, 40, 40`. The five lines were derived by hand from ratios modulo 7: doubling sends `1 → 2 → 4 → 1` and `3 → 6 → 5 → 3` (two triangles); multiplying by 6 pairs `1, 6`, `2, 5`, `3, 4`; multiplying by 3 is the division step, whose pairs out of `1, 2, 4` are `13, 26, 45` and out of `3, 5, 6` are `32, 51, 64`. Followed under the move: the two triangles swap, the two threes of division steps swap, the pairs summing to 7 stay. The derivation is in the author's note of 2 September 2026 on the six remainders, read whole. The table agrees with the author's own notes of 3 September 2026, which were read whole. |
| `1 : 4 : 2 : 8` does not single out 1/7 | `action_side.py selftest` | All six-step cycles of six things are conjugate, so they give the same cycle counts; one other was run. The twin move `(1 2 3)(4 5)` fixes the pair `{4,5}`. |

| The never-shown digits of 1/7 | `python3 prism.py selftest` | `9 − 3 = 6`, `9 − 0 = 9`; `9 − 1 = 8`, `9 − 4 = 5`, `9 − 2 = 7`. `6 × 142857 = 857142`. `9999 − 3069 = 6930`, and `6930 / 3069` is between 2 and 3. For 1/13 the block `076923` never shows 1, 4, 5, 8. |

## The sequences

| claim | command | by hand |
| :--- | :--- | :--- |
| 126 sequences: 46 / 17 / 8 / 1 / 54 | `python3 prism.py scan --oeis stripped.gz --names names.gz` | The whole output (426 lines) was read. Counts by rule added up: absent `1+2+5+5+5+3+7+5+7+7+7 = 54`. Of those, `reduction-track` repeats `digit-sum` in five bases (proved equal) and `class-number` repeats `alternating-sum` in seven, leaving 42 different lists. |
| The A-numbers named among those that agree | the same run | Names read in the output for A019320, A001122, A001913, A084680, A043292, A014657, A028416, A186635, A179382, A179787, A040106. |
| `hidden-silence` in base 10 begins 39, 63, 69, 117, 129 | `python3 prism.py selftest` | 39 as above. `1/63 = 0.(015873)`: `0−1+5−8+7−3 = 0`. 277 is the first prime: its period is 69 and channel 3 is silent (`scene 10 277`). |
| Four base-10 lists not found on oeis.org | searched on `2026-12-01` | Opening runs of `hidden-silence`, `all-sounding`, `alternating-sum`, `silent-count` were submitted to the OEIS search by a fetch; each page returned "Sorry, but the terms do not match anything in the table." Only those four, only by opening terms. |
| Bases 5, 6, 7, 12: `half-turn` and `no-fourth-root` part at terms 54, 16, 18, 28 | `python3 prism.py diverge half-turn no-fourth-root --base 5` (and 6, 7, 12) | `448 = 2^6 × 7`; the order of 5 modulo 449 is 14, even; `(449−1)/4 = 112 = 14 × 8`, so `5^112 = 1` and a fourth root exists. A040106 lists 47 terms, the last 367. |
| The track's length is the digit sum of the block | `python3 prism.py selftest`; `python3 prism.py diverge digit-sum reduction-track --base 3` | Worked by hand for base 3 and 7: remainders 1, 3, 2, 6, 4, 5; digits 0, 1, 0, 2, 1, 2; track 1, 8, 5, 4, 11, 2. A second implementation, written before the rule existed, agreed for every coprime modulus from 2 to 4000 in bases 2, 3, 5 and 7: 11,292 cases. |
| A179382 carries this for base 2; A179787 has no formula | the two entries, read in full from the archived export | A179382 has a formula line dated 28 May 2026. A179787 has a name, four comments, two example lines and cross-references, and no formula line. |

## The engine

| claim | command | by hand |
| :--- | :--- | :--- |
| The fast test for silence agrees with computing the channel at every position | `python3 prism.py selftest` | Compared there for every base up to 12 and every coprime modulus up to 150. |
| The digits and the remainders have the same silent channels | the same | The identity `(b − 1/z) R(z) = n A(z)` was derived by hand from the division step and checked at `z = 1` for 1/7: `9 × 21 = 189 = 7 × 27`. Channel 3 of the remainders: `2·1 − 3 − 2 + 2·6 − 4 − 5 = 0`. Compared by the program for every base up to 12 and coprime modulus up to 150. |
| Base shear | the same | `1/7` in base 17 by long division: `17 = 2×7+3`, `51 = 7×7+2`, `34 = 4×7+6`, `102 = 14×7+4`, `68 = 9×7+5`, `85 = 12×7+1`: digits `2 7 4 14 9 12`, remainders `1 3 2 6 4 5`. Channel 3: `2·2 − 7 − 4 + 2·14 − 9 − 12 = 0`. |
| A silent top channel for a composite modulus | the same; the search is not in the repository's tests | `190 = 2 × 5 × 19`; in base 7 the periods of the parts are 1, 4, 3, so the period is 12. `1/190` in base 7 has digits `0 0 1 5 4 3 1 3 0 2 5 6`; divided by `x⁴ − x² + 1` the digit polynomial leaves no remainder (quotient `x⁵ + 5x⁴ + 5x³ + 8x² + 5x + 6`). The carry identity was checked in a separate program for 571 moduli below 700 in seven bases, no exception, before being put in the self-test. The base-10 search to 40000 and a rerun of base 7 to 6000 used a second program that first discards every modulus with a part of full period; it found the same three base-7 cases as the first. `1/407` in base 10: `999999/407 = 2457`, digits `0 0 2 4 5 7`, channel 6: `0 + 0 − 2 − 8 − 5 + 7 = −8`. |
| The set of remainders is enough | the same; the search to 30000 is not in the repository's tests | `10^5 = 5 (mod 7)`; `1/7` in base 5 visits `1 5 4 6 2 3`; channel 3 of those: `2·1 − 5 − 4 + 2·6 − 2 − 3 = 0`. The search for primes with a hidden silence was run in a separate program on the remainders: base 10 to 30000 (one prime, 277); seven bases to 6000. |
| The signature rule agrees with the trace of the channel | the same | Six cycle types. For `3, 6, 6`: fixed points of the powers are `15, 0, 0, 3, 0, 0`; channel 1 trace `18/6 = 3`; channel 3 trace `(2·15 + 2·3)/6 = 6`. |
| A long period does not hang | `python3 prism.py scene 10 97` | Returns at once; a 32-digit cyclotomic value is reported with an unfactored composite part, which is what the program can honestly say. |
| Primality is proved below 3.3 × 10^24 | `python3 prism.py selftest` | The bound is the published one for the first thirteen primes as Miller–Rabin witnesses. The self-test includes 561, 3215031751, `2^61 − 1` and `2^67 − 1`. |

## Not checked

- Whether the absent sequences other than the four named are in the OEIS today. The export is dated; the live catalogue was consulted only for those four.
- Whether any of the absent sequences is of interest to the OEIS. That is its editors' judgement.
- Girstmair's papers themselves (see above).
- The first version's two PDF builds of its TeX source were not opened; its TeX source was read.
- Timing on any machine but this one.
