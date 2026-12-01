# Prismatic Lens

Point it at a repeating expansion such as 1/7 = 0.142857142857… and it splits the repeating block two ways at once: the **number** into the factors that build it, and the **digits** into one integer channel per factor. Laid side by side, the two splits show which factors of the number are written in its digits and which are only carried. From the channels it then generates integer sequences, and checks each against the OEIS.

Three small Python files, standard library only, exact integers throughout. Nothing to install.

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
  ...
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
| 2 | 11 | sounds ±11 | the factor 11 is in 142857 but not in its digits; it arrives by carrying. The 11 here is 11 × 1, where 1 is a class number (below) |
| 3 | 111 | **silent** | the factor 111 is written in the digits: `x⁵+4x⁴+2x³+8x²+5x+7 = (x²+x+1)(x³+3x²−2x+7)`, and at `x = 10` that is `142857 = 111 × 1287` with no carrying. This is also why `142 + 857 = 999` |
| 6 | 91 | sounds | the factor that holds the 7; the block has only part of it |

A silent channel is a factor you can see in the digits. A sounding one is a factor you cannot. That is the lens. And the silence is not a feature of the numerals: the remainders `1 3 2 6 4 5` have exactly the same silent channels as the digits (proved), so it belongs to the order in which the division walks. That order depends only on the base modulo 7, so bases 3, 10, 17 and 24 all show 1/7 the same silences, with different numerals: in base 17 the digits are `2 7 4 14 9 12`, the old digits plus the remainders. It works for any base and any modulus with no common factor: try `scene 10 13`, `scene 10 23`, `scene 10 39`, `scene 2 73`.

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
python3 prism.py scan --oeis stripped.gz --names names.gz
```

Against the OEIS export of 17 October 2026 (400,379 sequences), eighteen rules in bases 2, 3, 5, 6, 7, 10 and 12 gave 126 sequences:

| verdict | count | what it means |
| :--- | ---: | :--- |
| `AGREES` | 46 | a catalogued sequence matches on every term that could be compared, twenty or more |
| `DIFFERENT` | 17 | the nearest catalogued sequence shares an opening run and then differs; the term is given |
| `AGREES_BRIEFLY` | 8 | matches exist but on too few terms to mean anything |
| `AMBIGUOUS` | 1 | more than a dozen sequences match; the terms are too plain to identify one |
| `ABSENT` | 54 | no catalogued sequence contains ten consecutive terms of it |

The 46 are the check that the arithmetic is right: cyclotomic values (A019320 and its neighbours), primes with a given primitive root (A001122, A001913, …), the order of 10 modulo n (A084680), numbers dividing `10^k + 1` (A043292) and `2^k + 1` (A014657).

The 54 absent pairs are 42 different lists of terms (two pairs of rules provably or demonstrably give the same list). Those that come from the channels:

| rule | base 10 begins | what it is |
| :--- | :--- | :--- |
| `hidden-silence` | 39, 63, 69, 117, 129, 141, 177, 203, 207, 219, 259, 261, 273, 277, … | moduli with a factor written in the digits that complementary halves do not explain. `1/39 = 0.(025641)`, and `25641 = (x+1)(x²+x+1)(2x+1)` at `x = 10`. The first prime is 277 |
| `all-sounding` | 11, 21, 27, 31, 33, 37, 41, 43, 51, 53, 57, 67, 71, 79, … | moduli with no factor written in the digits at all |
| `silent-count` | 0, 1, 0, 0, 1, 3, 2, 0, 1, 0, 3, 0, 0, 0, 2, … | how many factors are written in the digits of 1/n, for n = 3, 7, 9, 11, 13, … |
| `alternating-sum` | 1, 1, 3, 5, 3, 5, 11, 5, 7, 13, 9, 3, 17, 9, 7, … | the alternating digit sum of 1/p divided by 11, for p = 7, 19, 23, 47, 59, 131, … It is the class number of discriminant −p |
| `complement` | bases 3, 5, 6, 7, 12 | moduli with complementary halves; catalogued for bases 2 and 10 only |

`hidden-silence`, `all-sounding` and `alternating-sum` are absent from the export in all seven bases. `silent-count` is absent in bases 6, 10 and 12; in the other four its terms are small enough that some catalogued sequence shares its first ten to sixteen and then differs or stops. The four base-10 lists above were also searched for on oeis.org on 1 December 2026 by their opening terms, and each returned no match.

**What `ABSENT` does not mean.** It does not mean new, and it does not mean interesting. It means absent from the copy searched, under a search for a run of consecutive terms. A sequence can be present under a transformation the search does not try. Whether any of these belongs in the OEIS is a judgement for its editors.

**Telling a sequence from its look-alike.** Two rules can agree for dozens of terms and then part, and a catalogue lists a few dozen terms. `diverge` compares two rules directly, with no catalogue:

```bash
python3 prism.py diverge alternating-sum class-number --base 10 --terms 150
python3 prism.py diverge half-turn no-fourth-root --base 5
```

```text
base 10: 'alternating-sum' and 'class-number' agree on all 150 terms compared. That is not a proof that they are the same.
base 5: 'half-turn' and 'no-fourth-root' agree for 53 terms and first differ at term 54: 449 against 457.
```

The first pair is the same sequence, by a theorem of K. Girstmair (1994): for a prime `p ≡ 3 (mod 4)` whose expansion has full period, the alternating sum of its digits is `(base + 1)` times a class number. The second pair is not the same: the catalogue's entry for the second rule (A040106) lists fewer than 54 terms, so a search by terms cannot see the difference.

## The other side: the same prism on a move

The remainders met while dividing 1 by 7 are 1, 3, 2, 6, 4, 5. Read as a move of six things, that is a six-step cycle, and the prism measures a move as readily as a block of digits.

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

The objects are built from the fifteen non-zero 4-bit words, the data words of the same Hamming code; the file's opening comment says how. Every count is exhaustive.

`1 : 4 : 2 : 8` are the first four digits of 142857. The program states the limits of that itself, as tests that must pass: every six-step cycle of six things gives the same four numbers, so they belong to that class of move and do not single out the remainder order of 1/7; the other kind of order-six move gives `3 : 4 : 4 : 4`; and the sum 15 splits as `5 × 3` and as `7 + 8`, so continuing with `5, 7` is one of four available continuations (142857, 142858, 142837, 142838). The 5 is not typed in: sort the fifteen pairs of remainders by the ratio of their two members modulo 7, and ratio 2 or 4 gives two triangles (on 1, 2, 4 and on 3, 5, 6), ratio 3 or 5 gives the six steps of the division, in two alternating threes, and ratio 6 gives the three pairs that sum to 7. Those are five lines of three words. It is an exact count, with its choice shown. It is not a derivation of the number, and no physical claim is made.

## What is proved, quoted, computed, open

| | status |
| :--- | :--- |
| The five identities hold together only at `r = 3`; the halves theorem | proved, [`proof/PROOF.md`](proof/PROOF.md) §1–2 |
| A silent channel is a cyclotomic factor dividing the digit polynomial; complementary halves silence every channel dividing half the period; for a prime modulus the top channel always sounds; the digits and the remainders have the same silent channels; the signature of a move | proved, §3 |
| The length of a reduction track is the digit sum of the block | proved, [`NOTE_reduction_tracks.md`](NOTE_reduction_tracks.md) |
| Channel 2 is `(base + 1)` × a class number | Girstmair's theorem, cited; checked here for 176 primes in seven bases |
| Other cyclic numbers do not read in the 7, 4, 3 scaffold; which cyclic numbers inherit 7, 13, 37 | computed over the ranges stated |
| The action-side table | exhaustive finite count |
| For a composite modulus whose parts each have a shorter period, the top channel is exactly the carries between the parts, and can fall silent: `1/190` in base 7 | proved, §3.5a; five cases found below 6000 in seven bases; none in base 10 below 40000 |
| What a hidden silence at a prime says about that prime. In base 10 the only prime below 30000 with one is 277; it has one in bases 3, 7 and 12 as well, and it is proved that which channels are silent depends only on the prime and the period | open |

## Check it yourself

```bash
python3 prism.py selftest
python3 verification/verify_lens.py
python3 action_side.py selftest
```

Every statement in all three is an assertion, and each is followed by a *twin*: the nearest case in which it is false, which must fail. The same three commands run on every push. [`CHECKED.md`](CHECKED.md) lists each claim on this page with the command that produces it and what was worked by hand beyond the command passing.

## The OEIS data is not here

This repository contains none of it, and must not: it is governed by the [OEIS End-User License](https://oeis.org/LICENSE). Download `stripped.gz` and `names.gz` from [oeis.org/wiki/Download](https://oeis.org/wiki/Download) and pass their paths. Everything except `scan` runs without them.

## Limits

- Orders are found by repeated multiplication, so a modulus in the millions is slow.
- Prime rules look below 60,000 and the channel rules below 4,000; a rule returns fewer terms than asked if it runs out.
- The catalogue search is by exact runs of terms. It does not try sign changes, shifts by a constant, or subsequences.
- A factor marked "composite, no factor below 200000" has not been factored further. Primality below 3.3 × 10^24 is proved; above that it is a strong test and says so.

## Licence and how this was made

[Apache-2.0](LICENSE). See [`NOTICE`](NOTICE).

The observation about 142857 and the prismatic normalization (the four integer channels for a six-step return, and the action-side table) are the author's. The code, proofs and pages here were written with an AI coding assistant under the author's direction, and checked by running and by hand as recorded in `CHECKED.md`; the author is solely responsible for the content.
