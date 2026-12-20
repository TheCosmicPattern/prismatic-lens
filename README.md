# Prismatic Lens — digits, carries and competing sequence rules

Exact integer tools for repeating expansions in arbitrary bases, cyclotomic factors, permutation actions, and sequence search. Follow the remainder orbit rather than treating its printed digits as the object itself.

**Two sequence rules agree for `53` terms and then disagree at term `54`: `449` versus `457`.** The lens finds the split, retains both rules, and searches their difference as a sequence in its own right. Applied to `1/7 = 0.(142857)`, it also separates the factor `111` already present in the digit polynomial from the factor `11` that enters through radix carrying—distinctions hidden by reading only the final integer.

**Which factorization actually determines a scene?** In the canonical Hamming-family bases, the original fifteen-expression grammar accepts the quotients at exactly $r=2,3$ (prime Mersenne length); the prescribed four-layer alignment accepts only $r=3$. The odd-period example $1/31$ then shows why prime inheritance must use divisor orders rather than just period 6. [Classification](proof/PROOF.md#classification-of-the-fifteen-expression-grammar) · [Exact prime-power inheritance](proof/PROOF.md#exact-prime-power-inheritance-in-every-base).

For positive integer addition followed by all available base divisions, [every starting value's fate is classified](NOTE_reduction_tracks.md#when-the-base-and-increment-share-factors), including shared factors: an identified cycle or an exactly certified additive escape. `track_scene(x,b,y)` decides the fate; `cyclic_track_states(x,b)` calculates all cyclic integers without tracing the larger scene. This contrasts with the [exact finite and eventually repeating parity reports in Collatz](https://github.com/TheCosmicPattern/collatz/blob/main/COLLATZ_COMBINED_CLOSURE.md#which-infinite-repeating-reports-are-actual-positive-integer-trajectories), where general termination is not yet attained. Even the radix itself may be discerned from [partial spacing records](https://github.com/TheCosmicPattern/dossiers/blob/main/OPERATORS/OP_20_UNDERSCORE_BLANK_AND_SUBSCRIPT_SUPERSCRIPT_DOSSIER.md#can-irregular-spacing-observations-discern-the-radix-itself).

Reproduce the first contrast with `python3 prism.py diverge half-turn no-fourth-root --base 5`, then run the scene below. [The proofs](proof/PROOF.md) connect digit channels to remainder walks; [the check record](CHECKED.md) separates proofs, finite comparisons, and catalogue searches. A match on finitely many terms is not an identity, and a search miss is not a novelty claim. The same integer-channel construction also reads permutations through `action_side.py` and supports a content-addressed `mmap` search of the supplied OEIS archive.

Three Python `3.9+` files, exact integers throughout, standard library only. Nothing to install. *(Proofs & verification hubs: [`proof/PROOF.md`](proof/PROOF.md) · [`NOTE_reduction_tracks.md`](NOTE_reduction_tracks.md) · [`CHECKED.md`](CHECKED.md) · [`CHANGES.md`](CHANGES.md).)*

```bash
python3 prism.py scene 10 7
```

```text
1/7 in base 10
  period      6   (the order of 10 modulo 7)
  repetend    142857   digits 1 4 2 8 5 7
  orbit       1 3 2 6 4 5   (remainders the digits are read from)
  spectrum    10^6 - 1 = Phi_1 * Phi_2 * Phi_3 * Phi_6
              Phi_1(10) = 9 = 3^2
              Phi_2(10) = 11 = 11
              Phi_3(10) = 111 = 3 * 37
              Phi_6(10) = 91 = 7 * 13   <- carries the modulus
              product equals 10^6 - 1: True
  complement  10^3 = -1 (mod 7): the second half of the block is the complement of the first; each pair of digits sums to 9: True
  [seven lines left out here: which digits occur, how the blocks add up, the division steps]
  prism       channel 1: 27 27 27 27 27 27
  prism       channel 2: -11 11 -11 11 -11 11
  prism       channel 3: 0 0 0 0 0 0   (silent)
  prism       channel 6: -10 -14 -4 10 14 4
              the channels sum, at each position, to 6 x its digit
  two sides   divisor | number side: Phi_d(base) | digit side: channel d at the first position
                 1 | 9 | sounds, 27  (the digit sum)
                 2 | 11 | sounds, -11
                 3 | 111 | silent: Phi_3(x) divides the digits as a polynomial, other factor x^3 + 3x^2 - 2x + 7
                 6 | 91  (the block has only part of it) | sounds, -10
```

## How to read that

The block has six digits, and 6 has four divisors: 1, 2, 3, 6.

**The number side.** `999999 = 9 × 11 × 111 × 91`, one factor for each divisor. The 7 sits inside the last one, so `142857 = 999999 / 7` keeps all of 9, 11 and 111 and only the 13 of 91.

**The digit side.** The same four divisors give four *channels*: fixed patterns of small whole numbers, laid over the digits starting at each position in turn and summed. Nothing is divided or rounded, and the four channels add back to exactly six times each digit.

**Side by side.**

| divisor | factor of 999999 | what its channel does | meaning |
| ---: | ---: | :--- | :--- |
| 1 | 9 | sounds 27 | the digit sum |
| 2 | 11 | sounds ±11 | 11 divides the evaluated integer, but x+1 does not divide its digit polynomial. The 11 here is 11 × 1, where 1 is a class number (below) |
| 3 | 111 | **silent** | the factor 111 is written in the digits: `x⁵+4x⁴+2x³+8x²+5x+7 = (x²+x+1)(x³+3x²−2x+7)`, and at `x = 10` that is `142857 = 111 × 1287` with no carrying. This is also why `142 + 857 = 999` |
| 6 | 91 | sounds | the factor that holds the 7; the block has only part of it |

Silence guarantees a factor in the digit polynomial; sounding does not decide whether its evaluated factor divides the integer. Even each channel separately admitting an integral carry does not guarantee [one integer carry across all channels](proof/PROOF.md#33a-separate-integral-carry-solutions-need-not-assemble-into-an-integral-cyclic-carry). For six decimal places the separate tests miss two seam classes (333333 and 666666 modulo 999999). And the silence is not a feature of the numerals: the remainders `1 3 2 6 4 5` have exactly the same silent channels as the digits (proved), so it belongs to the order in which the division walks. That order depends only on the base modulo 7, so bases 3, 10, 17 and 24 all show 1/7 the same silences, with different numerals: in base 17 the digits are `2 7 4 14 9 12`, the old digits plus the remainders. It works for any base and any modulus with no common factor: try `scene 10 13`, `scene 10 23`, `scene 10 39`, `scene 2 73`.

## The finding it grew from

The first version of this repository was about one observation. The binary Hamming code with 3 check bits has length `n = 7`, `k = 4` data bits and `r = 3` checks, and `7 + 3 = 10`. In those terms:

```text
   9 = r²            11 = n + k           111 = r(2^k + nr)           91 = n(2n − 1)
   142857 = r³ (n + k)(2n − 1)(2^k + nr) = 27 × 11 × 13 × 37
```

This version proves more than the first one claimed and claims less than the first one implied.

- **Proved.** Take any positive integer `r`, put `n = 2^r − 1`, `k = n − r`, `b = n + r`. Each of the last three identities above, and the factorization of the block, holds at `r = 3` and at no other `r`. No primality is assumed. The first identity also holds at `r = 1` and `2`. ([`proof/PROOF.md`](proof/PROOF.md), Theorem 1.)
- **Proved.** `857 − 142 = 5 × 143` and `1/7 − 142/999 = 5/6993`. The 5 is `n − 2` in both, by a theorem that holds in every base whenever the halves are complements. It equals half the base only at `r = 3`. (Theorem 2.)
- **Bounded.** The expressions on the right were chosen by looking at 142857. The proof says that, once they are fixed, 3 is the only place they are met. It does not say such a reading is unique to 142857: fourteen numbers between 100000 and 200000 can be read in the same scaffold, `111111` among them. The verifier asserts that too.

[`CHANGES.md`](CHANGES.md) goes through the first version statement by statement and records what became of each.

## Sequences from the channels

Each rule is one sentence and one function. Nothing is fitted to a target.

```bash
python3 prism.py rules
python3 prism.py scan --oeis stripped.gz --names names.gz --fetch ~/.cache/prismatic-lens
python3 prism.py residual half-turn no-fourth-root --base 2 --oeis stripped.gz
python3 prism.py index --oeis stripped.gz --out ~/.cache/prismatic-lens/oeis.pidx
python3 prism.py where --oeis stripped.gz --index ~/.cache/prismatic-lens/oeis.pidx
python3 prism.py loda "mov \$1,1 | lpb \$0 | mul \$1,\$0 | sub \$0,1 | lpe | mov \$0,\$1" --terms 8
```

The term file lists a few dozen terms of each sequence. The OEIS serves a long list (a b-file, often a thousand terms or more) for every sequence. `--fetch` gets one, from oeis.org, only for a candidate whose listed terms ran out while it was still matching, and keeps it in the folder you name; `--entries` reads them from a local copy of the OEIS data repository instead. One request per sequence, ever, a second apart, and nothing is sent but the A-number.

Against a copy of the OEIS term file dated 8 June 2026 (396,373 sequences), with the 66 long lists it needs fetched from oeis.org on 1 December 2026, nineteen rules in bases 2, 3, 5, 6, 7, 10 and 12, 150 terms each, gave 133 sequences:

| verdict | count | what it means |
| :--- | ---: | :--- |
| `AGREES` | 51 | a catalogued sequence lines up with ours and matches every term that could be compared, twenty or more, and the match says enough to mean something |
| `ABSENT` | 81 | no catalogued sequence is found to be this one. Every one that lines up with ours from its start goes on to differ; the nearest is named, with the term where it parts |
| `TIED` | 0 | one catalogued sequence matches two of our rules, which part from each other beyond where its terms end. Its terms cannot say which it is. There were 2 before the long lists were fetched |
| `CONSTANT` | 1 | every term is the same value: the rule says nothing in that base |
| `UNDECIDED` | 0 | a catalogued sequence lines up and matches, but on fewer than twenty terms because its own terms run out |

### How a verdict is reached, and why

The first pass of this scan searched for a run of ten terms and compared against the listed terms only. Of 126 sequences it left 26 unsettled: 17 "nearest differs", 8 "agrees on too few terms", 1 "too plain to identify". Each of those was a defect of the search, and each defect is now a test the scan applies to every sequence.

| the first pass said | what it was | the test that settles it |
| :--- | :--- | :--- |
| 8 agree on too few terms | In every case the match was our opening run turning up at the **tail** of an unrelated sequence's listed terms, after terms ours has no counterpart for, where its terms then ran out. None lines up with ours from its start and survives. All eight are absent. | **Lining up.** A catalogued sequence that is the rule starts within three terms of where ours starts. A run found only deep inside one is not that sequence from its start. |
| 17 nearest differs | All absent. Four are true look-alikes, catalogued sequences with a neighbouring definition: `half-turn` in bases 6, 7, 12 against "no fourth root" (A040108, A040113, A040125; they part at terms 16, 18, 28) and `odd-period` in base 12 against "a fourth root exists" (A040124; term 15). Two (`period` in bases 6 and 12) had shared a run of zeros and small values with unrelated sequences; behind them was a convention: the catalogue has that rule, with 0 where the base and `n` share a factor, for bases 3, 5, 7 and 10, and for bases 2 and 6 only over coprime `n`. The other eleven shared ten to seventeen small values with unrelated sequences. | **Weighing.** Agreement counts by what it says: each matched term is weighed by how common its value is among our own terms. Twenty 1s and 2s say little; twenty distinct primes say a great deal. And a sibling rule, `period-coprime`, which meets the catalogue's entries in bases 2, 3, 5, 6, 7 and 10 (A002326, A053446, A050977, A053449, A053450, A002329) and finds none for base 12. |
| 1 too plain to identify | `excluded-digits` in base 2 is zero for every `n`: a binary expansion of `1/n`, `n ≥ 3`, starts with a 0 and is not all zeros, so both digits occur. | **Constant.** A rule whose terms are all one value is reported as saying nothing. |
| (46 agree) | One was false. `half-turn` in base 5 "agreed" with A040106 on all 47 of its listed terms. So did `no-fourth-root`. The two rules part at term 54. | **Ties.** When one catalogued sequence matches two rules whose own lists differ, the scan says so and gives the term where they part. Its long list settles it: against A040106's 1,000 terms `no-fourth-root` agrees on all 150 compared and `half-turn` parts at term 54 (449 against 457). Its definition says the same: "primes p such that x^4 = 5 has no solution mod p". |

Of the agreement lines the scan prints (up to three for each sequence), 53 now rest on a long list and 11 on listed terms. The long lists exposed no further false agreement: the only verdicts they changed are the tied pair. The term file is the June copy because that is the one at hand; the first pass, and the names quoted, are from the export of 17 October 2026 (400,379 sequences), which is on a drive not attached when this ran.

### Where the scan used to discard, and what stands there now

A search throws things away at particular places. Each of these was one, and each now holds something: a free resource that already existed, or a piece of the author's own mathematics of addressing by content, used where it is the simpler tool.

| the scan used to | what stands there now |
| :--- | :--- |
| give up when a candidate's listed terms ran out | its long list, fetched for that candidate alone (`--fetch`). The OEIS already serves one for every sequence |
| stop at "the nearest sequence differs" | the **residual**: each side's terms the other lacks, kept as a sequence and looked up (`residual`). For `half-turn` against `no-fourth-root` it is one-sided in every base, which is a theorem ([`proof/PROOF.md`](proof/PROOF.md) §4a), and what is left over, the primes where the order is even although a fourth root exists (base 2: 113, 257, 281, 353, 577, …), was looked up for bases 2, 3, 5 and 10 and matches no catalogued sequence of this copy |
| read all 400,000 rows again for every run it tried, and try only our first four positions | an **index addressed by content** (`index`, `where`): each window of terms computes its own address through a fingerprint that composes, `F(a + b) = turn(F(a), 7·len(b)) XOR F(b)`, and the index is laid out in two passes in which counts become offsets, with no stored pointers. It can be written to disk as one 16-byte-aligned flat binary file (`index --oeis stripped.gz --out FILE`) and read directly in place via `mmap` (`where --index FILE`), verified on open by walking a `[7,4,3]` fold-form junction tape over its 4096-byte pages backward. Every position of all 133 sequences was looked up in about a minute. Finding: no catalogued sequence begins inside one of ours beyond its first four terms |
| look up a rule whose terms are all one value | nothing: it is reported as constant and not looked up. (In the first fetching run that lookup asked for 432 sequences no verdict used, beside the 66 the verdicts did use; that is fixed) |

The 51 are the check that the arithmetic is right: cyclotomic values (A019320 and its neighbours), primes with a given primitive root (A001122, A001913, …), the order of 10 modulo n (A084680), numbers dividing `10^k + 1` (A043292) and `2^k + 1` (A014657).

The 81 absent pairs are 69 different lists of terms: `reduction-track` gives the same list as `digit-sum` (proved; the pair is absent in bases 5, 6, 7, 10 and 12 and agrees with the catalogue in bases 2 and 3) and `class-number` the same as `alternating-sum` (Girstmair's theorem; the pair is absent in all seven). Those that come from the channels:

| rule | base 10 begins | what it is |
| :--- | :--- | :--- |
| `hidden-silence` | 39, 63, 69, 117, 129, 141, 177, 203, 207, 219, 259, 261, 273, 277, … | moduli with a factor written in the digits that complementary halves do not explain. `1/39 = 0.(025641)`, and `25641 = (x+1)(x²+x+1)(2x+1)` at `x = 10`. The first prime is 277 |
| `all-sounding` | 11, 21, 27, 31, 33, 37, 41, 43, 51, 53, 57, 67, 71, 79, … | moduli with no factor written in the digits at all |
| `silent-count` | 0, 1, 0, 0, 1, 3, 2, 0, 1, 0, 3, 0, 0, 0, 2, … | how many factors are written in the digits of 1/n, for n = 3, 7, 9, 11, 13, … |
| `alternating-sum` | 1, 1, 3, 5, 3, 5, 11, 5, 7, 13, 9, 3, 17, 9, 7, … | the alternating digit sum of 1/p divided by 11, for p = 7, 19, 23, 47, 59, 131, … It is the class number of discriminant −p |
| `complement` | bases 3, 5, 6, 7, 12 | moduli with complementary halves; catalogued for bases 2 and 10 only |

The first four are absent in all seven bases. The four base-10 lists above were also searched for on oeis.org on 1 December 2026 by their opening terms, and each returned no match.

**What `ABSENT` does not mean.** It does not mean new, and it does not mean interesting. It means that in the copy searched no sequence was found to be this one. A sequence can be present under a transformation the search does not try, as the order of `b` modulo `n` was until the coprime rule was added. Whether any of these belongs in the OEIS is a judgement for its editors.

**Telling a sequence from its look-alike.** Two rules can agree for dozens of terms and then part, and a catalogue lists a few dozen terms. `diverge` compares two rules directly, with no catalogue:

```bash
python3 prism.py diverge alternating-sum class-number --base 10 --terms 150
python3 prism.py diverge half-turn no-fourth-root --base 5
```

```text
base 10: 'alternating-sum' and 'class-number' agree on all 150 terms compared. That is not a proof that they are the same.
base 5: 'half-turn' and 'no-fourth-root' agree for 53 terms and first differ at term 54: 449 against 457.
```

The first pair is the same sequence, by a theorem of K. Girstmair (1994): for a prime `p ≡ 3 (mod 4)` whose expansion has full period, the alternating sum of its digits is `(base + 1)` times a class number. The second pair is not the same. It is the pair the scan reports as tied when it has only listed terms, and settles when it has the long list. In the other bases the same two rules part sooner: at term 20 in base 2, 28 in base 3, 33 in base 10.

## The other side: the same prism on a move

The remainders met while dividing 1 by 7 are 1, 3, 2, 6, 4, 5. After three digits each remainder has changed to its complement. The changes are **5, 1, 3, −5, −1, −3**. Modulo seven these are the preceding remainders. In base five the same rule points forward.

**Can you recover a step without the labels?** Keep at least two copies of every proper seventh. Record which selections of two or three occurrences sum to a whole number, then erase the fractions. The [proof for every denominator](proof/PROOF.md#can-the-direction-be-recovered-after-erasing-the-numbers) explains why even a missing completion can fix a sum. In `action_side.recover_steps(count, selections, bases)` a selection lists distinct occurrence indices starting at zero. The returned maps keep every copy with its type, and the empty set represents the zero residue. The steps also work when distinct starts merge.

```bash
python3 action_side.py
```

```text
object     count   channels 1 : 2 : 3 : 6   cycles
words         15   3 : 2 : 6 : 4            1 of length 3, 2 of length 6
readers       15   3 : 2 : 6 : 4            1 of length 3, 2 of length 6
lenses        28   10 : 6 : 8 : 4           2 of length 1, 4 of length 2, 2 of length 3, 2 of length 6
contacts     105   19 : 16 : 38 : 32        3 of length 3, 16 of length 6
sections     120   20 : 20 : 40 : 40        20 of length 6
flags        420   74 : 66 : 148 : 132      8 of length 3, 66 of length 6
settings    3360   560 : 560 : 1120 : 1120  560 of length 6

sections minus contacts, channel by channel: 1 : 4 : 2 : 8   (sum 15)
```

The objects are built from the fifteen non-zero 4-bit words, the data words of the same Hamming code; the file's opening comment says how. Every count is exhaustive. Two further finite realizations live in `action_side.py` (`action_side.py selftest`):

- **Bit-rotation with complement (`rotate_complement_step`, `rotate_complement_cycles`).** On 3-bit words `1..6`, the move `x -> -2x (mod 7)` (the inverse of the base-10 remainder cycle `1 -> 3 -> 2 -> 6 -> 4 -> 5 -> 1`, and directly the base-5 remainder cycle) is *rotate one place, then complement every bit*. Generalized to all `2^n` `n`-bit words, Burnside's lemma gives its cycle count as `1, 3, 2, 6, 4, 14, 10, 36, …` — half the necklace count (`A000013`) at odd widths and the necklace count (`A000031`) at even widths.
- **Extended Hamming codes under `S_8` and the 30 Fano planes (`s8_realization`, `fano_remainder_action`).** The 30 extended `[8,4,4]` binary Hamming codes on 8 positions split under `A_8` into the 15 words and 15 readers (opposite-side intersections of size 8 for the 105 contacts and size 2 for the 120 sections). Every one of the 40,320 permutations of `S_8` induces a matrix `P(sigma)` in `GL(4,2)` — each of the 20,160 matrices once for an even permutation and once for an odd permutation — obeying `P(sigma^-1) = P(sigma)^-1` on even permutations and `P(sigma^-1) = P(sigma)^T` on odd permutations, while the 28 single transpositions of `S_8` map bijectively onto the 28 non-degenerate alternating forms (4 of which are involutory, `B^2 = I`). On `{1..7}`, the base-10 remainder map `x -> 3x (mod 7)` fixing `7` splits the 30 Fano planes (`STS(7)`) into three 2-cycles and four 6-cycles (signature `7 : 7 : 8 : 8`), swapping the unique pair of shift-invariant cyclic Fano planes (difference sets `{1, 2, 4}` and `{3, 5, 6}`), whose `7 × 7` cross-incidence matrix `B = A_+ A_-^T` obeys `B B^T = 4I + 11J`.

`1 : 4 : 2 : 8` are the first four digits of 142857. The program states the limits of that itself, as tests that must pass: every six-step cycle of six things gives the same four numbers, so they belong to that class of move and do not single out the remainder order of 1/7; the other kind of order-six move gives `3 : 4 : 4 : 4`; and the sum 15 splits as `5 × 3` and as `7 + 8`, so continuing with `5, 7` is one of four available continuations (142857, 142858, 142837, 142838). The 5 is not typed in: sort the fifteen pairs of remainders by the ratio of their two members modulo 7, and ratio 2 or 4 gives two triangles (on 1, 2, 4 and on 3, 5, 6), ratio 3 or 5 gives the six steps of the division, in two alternating threes, and ratio 6 gives the three pairs that sum to 7. Those are five lines of three words. It is an exact count, with its choice shown. It is not a derivation of the number, and no physical claim is made.

## What is proved, quoted, computed, open

| | status |
| :--- | :--- |
| The five identities hold together only at `r = 3`; the halves theorem; which cyclic numbers inherit 7, 13 and 37 | proved, [`proof/PROOF.md`](proof/PROOF.md) §1–2a |
| A silent channel is a cyclotomic factor dividing the digit polynomial; complementary halves silence every channel dividing half the period; for a prime modulus the top channel always sounds; the digits and the remainders have the same silent channels; the signature of a move | proved, §3 |
| The length of a reduction track is the digit sum of the block | proved, [`NOTE_reduction_tracks.md`](NOTE_reduction_tracks.md) |
| Channel 2 is `(base + 1)` × a class number | Girstmair's theorem, cited; checked here for 176 primes in seven bases |
| Other cyclic numbers do not read in the 7, 4, 3 scaffold | computed, over the range the verifier states |
| The action-side table | exhaustive finite count |
| For a composite modulus whose parts each have a shorter period, the top channel is exactly the carries between the parts, and can fall silent: `1/190` in base 7 | proved, §3.5a; five cases found below 6000 in seven bases. In base 10 no modulus below 40000 has one: 8,001 are excluded by proof and the other 7,996 were tested |
| What a hidden silence at a prime says about that prime. In base 10 the only prime below 30000 with one is 277; it has one in bases 3, 7 and 12 as well, and it is proved that which channels are silent depends only on the prime and the period | open |

## Check it yourself

```bash
python3 prism.py selftest
python3 verification/verify_lens.py
python3 action_side.py selftest
```

Every statement in all three is an assertion, and each is followed by a *twin*: the nearest case in which it is false, which must fail. The same three commands run on every push. [`CHECKED.md`](CHECKED.md) lists each claim on this page with the command that produces it and what was worked by hand beyond the command passing.

## The OEIS data is not here

This repository contains none of it, and must not: it is governed by the [OEIS End-User License](https://oeis.org/LICENSE). Download `stripped.gz` and `names.gz` from [oeis.org/wiki/Download](https://oeis.org/wiki/Download) and pass their paths. Long lists fetched with `--fetch` go to a folder you name, outside this repository. Everything except `scan`, `where` and the lookup in `residual` runs without any OEIS data.

## Limits

- Orders are found by repeated multiplication, so a modulus in the millions is slow.
- Prime rules look below 60,000 and the channel rules below 4,000; a rule returns fewer terms than asked if it runs out.
- The catalogue search is by exact runs of terms. It does not try sign changes, shifts by a constant, or subsequences.
- A factor marked "composite, no factor below 200000" has not been factored further. Primality below 3.3 × 10^24 is proved; above that it is a strong test and says so.

## Licence and how this was made

[Apache-2.0](LICENSE). See [`NOTICE`](NOTICE).

The observation about 142857 and the prismatic normalization (the four integer channels for a six-step return, and the action-side table) are the author's. The code, proofs and pages here were written with an AI coding assistant under the author's direction, and checked by running and by hand as recorded in `CHECKED.md`; the author is solely responsible for the content.

[Explore connected scenes](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#what-changes-when-every-digit-can-participate) · [Workshop map](https://github.com/TheCosmicPattern/TheCosmicPattern).
