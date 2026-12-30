# Prismatic Lens

**Why does 111 divide 142857 in a way that 11 doesn't?** Replace ten by a variable and keep the six digits. The factor $x^2+x+1$ divides the resulting polynomial. The factor $x+1$ leaves remainder 11. Evaluating at ten hides the difference.

[Try the calculation](#how-to-read-that) · [Which digits can stay zero?](#which-digits-can-stay-zero) · [Find the first disagreement](#sequences-from-the-channels) · [Check the proofs](proof/PROOF.md) · [Run the tests](#check-it-yourself)

## Outstanding findings

[The program](prism.py) uses only Python 3.9 or later and its standard library. Start with long division, without a catalogue. Each remainder supplies the next digit. Can you predict what changing the denominator will do to the two factors?

```bash
python3 prism.py scene 10 7
```

```text
1/7 in base 10
  period      6   (the order of 10 modulo 7)
  repetend    142857   digits 1 4 2 8 5 7
  orbit       1 3 2 6 4 5   (remainders the digits are read from)
  carries     1 3 2 7 5 6   (counts by cut, uniform additions 1 to 8)
  spectrum    10^6 - 1 = Phi_1 * Phi_2 * Phi_3 * Phi_6
              Phi_1(10) = 9 = 3^2
              Phi_2(10) = 11 = 11
              Phi_3(10) = 111 = 3 * 37
              Phi_6(10) = 91 = 7 * 13   (gcd with 7 = 7)
              product equals 10^6 - 1: True
  complement  10^3 = -1 (mod 7): the second half of the block is the complement of the first; each pair of digits sums to 9: True
  tableau     1x1  2x1  4x1  5x1  7x1  8x1   (digit x times seen; 0 ordered pairs of positions share a digit)
  excluded    0 3 6 9   (digits that never occur)
  separation  1 consecutive digit(s) tell every position apart
  blocks      of 1: sum 27 = 3 x 9
  blocks      of 2: sum 99 = 1 x 99
  blocks      of 3: sum 999 = 1 x 999
  steps       10 x remainder = digit x 7 + next remainder, at every position: True
  prism       channel 1: 27 27 27 27 27 27
  prism       channel 2: -11 11 -11 11 -11 11
  prism       channel 3: 0 0 0 0 0 0   (silent)
  prism       channel 6: -10 -14 -4 10 14 4
              the channels sum, at each position, to 6 x its digit
  two sides   divisor | number side: Phi_d(base) | digit side: channel d at the first position
                 1 | 9 | sounds, 27  (the digit sum)
                 2 | 11 | sounds, -11
                 3 | 111 | silent: Phi_3(x) divides the digits as a polynomial, other factor x^3 + 3x^2 - 2x + 7
                 6 | 91  (gcd with block = 13) | sounds, -10
```

## How to read that

The block has six digits, and 6 has four divisors: 1, 2, 3, 6.

**The number side.** `999999 = 9 × 11 × 111 × 91`, one factor for each divisor. The 7 sits inside the last one, so `142857 = 999999 / 7` keeps all of 9, 11 and 111 and only the 13 of 91.

Keep the same product and change the denominator to 21. Both 9 and 111 share a factor of 3 with 21. Both still divide the block 47619, since the product contains three factors of 3 and the division removes one. The last factor, 91, shares 7 with 21 and only 13 survives. Run `python3 prism.py scene 10 21` to compare the two columns.

**The digit side.** The same four divisors give four *channels*: fixed patterns of small whole numbers, laid over the digits starting at each position in turn and summed. Nothing is divided or rounded, and the four channels add back to exactly six times each digit.

**Side by side.**

| divisor | factor of 999999 | what its channel does | meaning |
| ---: | ---: | :--- | :--- |
| 1 | 9 | sounds 27 | the digit sum |
| 2 | 11 | sounds ±11 | 11 divides the evaluated integer, but x+1 does not divide its digit polynomial. The 11 here is 11 × 1, where 1 is a class number (below) |
| 3 | 111 | **silent** | Each digit and the one three places away sum to 9, forcing this channel to vanish. Its polynomial factorization is `x⁵+4x⁴+2x³+8x²+5x+7 = (x²+x+1)(x³+3x²−2x+7)`. At `x = 10` this gives `142857 = 111 × 1287`. |
| 6 | 91 | sounds | Of the factors of `91 = 7 × 13`, only 13 divides the block 142857. |

Silence gives a polynomial factor. A sounding channel can still have its numerical factor. The remainders `1 3 2 6 4 5` have exactly the same silent channels as the digits. In base 17 the digits are `2 7 4 14 9 12`, the old digits plus the remainders. The same silence persists since the step depends only on the base modulo seven. [Why this works in every coprime base](proof/PROOF.md#3-the-prism). Try `scene 10 13`, `scene 10 23`, `scene 10 39` or `scene 2 73`.

### Can you read the block from the carries alone?

Cover the digits. Add `111111` through `888888` separately to the original word, rotating the starting position each time. Count how many additions overflow at each start. For `1 3 2 7 5 6` add one wherever the next count drops, including the return from 6 to 1. This gives `1 4 2 8 5 7`. Try `from prism import carry_preimages` and `list(carry_preimages(10, [1,3,2,7,5,6]))`. [What if adjacent counts agree or the order is lost?](proof/PROOF.md#can-the-carry-counts-recover-the-digits)

### Which digits can stay zero?

The four separate factors all divide `333333`. Their product does not. One cyclic decimal carry would have to equal $1/3$. In fact any six-place difference passing those separate tests and failing the combined one must change every place. [Try changing just the permitted zeros](https://github.com/TheCosmicPattern/prismatic-lens/issues/1).

```sh
python3 prism.py discrepancy 10 6
python3 prism.py discrepancy 2 18 --unsigned
python3 prism.py discrepancy 2 18
python3 prism.py discrepancy 2 18 --quiet 0 1 3
python3 prism.py discrepancy 2 18 --quiet 0 1 2
```

With eighteen binary places, ordinary digits need nine ones. Allow signed differences. Six nonzeros suffice, repeating `0 0 1 0 0 −1` three times. Of positions 0, 1 and 2 any two can stay zero at that cost. Require all three and seven nonzeros become necessary. Compare [the proof and all minimizing placements](proof/PROOF.md#how-many-places-can-stay-quiet) with [the independent block count](CHECKED.md#the-lens). Positions start at zero on the left. `--active` requires nonzero digits. The count distinguishes words at their actual places.

When several digits meet in a column, their sum can exceed nine. Which subsets made the six carries `222222`? Twenty work. [Show the digit at one position](proof/PROOF.md#which-subset). If it is zero, six remain, including mask 61.

## The Hamming scaffold and cyclotomic alignments

The binary Hamming code with `r = 3` check bits has length `n = 2^r − 1 = 7`, `k = n − r = 4` data bits, and radix `b = n + r = 10`. At `r = 3`:

```text
   9 = r²            11 = n + k           111 = r(2^k + nr)           91 = n(2n − 1)
   142857 = r³ (n + k)(2n − 1)(2^k + nr) = 27 × 11 × 13 × 37
```

[Theorem 1](proof/PROOF.md#1-the-five-identities-and-where-each-holds) gives $r=3$ for the joint alignment. The first identity also holds at 1 and 2. Under a different test, [the factor grammar](proof/PROOF.md#classification-of-the-fifteen-expression-grammar) itself admits the quotient at $r=2$. Fourteen integers from 100000 through 200000 factor into the prescribed expressions, including 111111.

For a full period of $1/n$ whose halves are complementary, put $H=b^{m/2}$ where $m$ is the period. [Theorem 2](proof/PROOF.md#2-the-two-halves) gives the difference $(n-2)(H+1)/n$ between the second half and the first. For $1/7$, $857-142=5\cdot143$ and $1/7-142/999=5/6993$. For $1/13$, $923-076=11\cdot77$. The coefficient $n-2$ equals half the base only at $r=3$ within the family $n=2^r-1,\ b=n+r$.

The [residue orbits](proof/PROOF.md#which-subset) $\{1,2,4\}$ and $\{3,5,6\}$ stay disjoint. A power of two preserves each. Ten exchanges them. The associated binary codes intersect in two words, 0 and 127.

**Carry the instrument through a chart change.** For a permutation matrix $P$ let $H'=HP^{-1}$. Then $s'_{PB}(y)=P s_B(y)$ by uniqueness of the correction on the permuted basis. A parity mask must therefore move by $P$ too, since $(Pm)^T P s_B=m^T s_B$. Induct on the answers and the entire [five-question experiment](https://github.com/TheCosmicPattern/Rubicon#what-does-a-previous-answer-buy) follows the same branches. Keeping the mask fixed can reverse the very first answer. Swap positions 1 and 2 in the positional chart and take the basis at 1, 2, 4. The correction of syndrome 1 moves from position 1 to 2. Its old mask reads zero. The carried mask still reads one.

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

When the listed terms run out, `--entries DIR` looks for A000045 in `DIR/files/A000/b000045.txt`. Use it alone with a dated copy for an offline comparison. A missing file or a gap in its indices leaves the listed terms in use. With `--fetch CACHE`, the scan can also use `CACHE/b000045.txt` or download a replacement. Usable local entries take precedence. The scan checks each candidate once per run and pauses one second after each download attempt. A failed download leaves the listed comparison available for a later retry.

On December 1 the scan compared 19 rules in seven bases (2, 3, 5, 6, 7, 10 and 12), generating up to 150 terms per setting. The comparison used the June 8, 2026 term file (396,373 entries) and longer lists fetched on December 1. The 133 verdicts break down as follows.

| verdict | count | what it means |
| :--- | ---: | :--- |
| `AGREES` | 51 | a catalogued sequence lines up with ours and matches every term that could be compared, twenty or more, and the match says enough to mean something |
| `ABSENT` | 81 | no catalogued sequence is found to be this one. Every one that lines up with ours from its start goes on to differ; the nearest is named, with the term where it parts |
| `TIED` | 0 | one catalogued sequence matches two of our rules, which part from each other beyond where its terms end. Its terms cannot say which it is. There were 2 before the long lists were fetched |
| `CONSTANT` | 1 | all generated terms have the same value, so the scan skips the catalogue lookup |
| `UNDECIDED` | 0 | a placement near the start still matches, but the run is too short or its values repeat too often to identify the rule |

### How a verdict is reached, and why

Try `4, 7, 11, 16` against `4, 7, 99, 4, 7, 11, 16`. The first 4 leads to a disagreement. The second starts a match. A gap in `4, 7, ?, 11, 16` leaves the middle position unknown. Dropping it would create a match. The [scanner and index](CHECKED.md#the-sequences) reject incomplete listed rows. Supply a nonempty file with one row per identifier and consecutive decimal entries, for example `A000000 ,4,7,11,16,` as a local test.

### Extending, differencing, and locating sequences

- A longer list can extend a comparison when its indexed terms are consecutive and contain the entire listed row. For example, suppose the catalogue lists `4, 7, 11, 16`. If that row occurs twice in the longer list, followed by `22, 29` and `22, 30`, both placements establish the next term, 22. The comparison ends there. Reordering the two occurrences gives the same evidence.
- `residual` lists the sampled terms found on only one side. For two increasing lists the comparison ends at the smaller last term. If either list decreases, the command compares the observed prefixes and preserves repeated occurrences. For `half-turn` and `no-fourth-root`, the [one-sided relation holds for the full lists](proof/PROOF.md#4a-a-relation-the-scan-surfaced). The remaining primes begin 113, 257, 281, 353, 577 in base 2. Searches in bases 2, 3, 5 and 10 found no catalogue match in the June 2026 copy.
- `where` searches every generated rule position against the indexed starts of each catalogue row. It reports matching placements beyond rule position four and the number of distinct entries they reach. The historical scan found zero such placements across 133 rule-and-base settings. [Examples and timings](CHECKED.md#the-sequences)

The index uses `F(a + b) = turn(F(a), 7·len(b)) XOR F(b)` to locate candidate windows. Two passes lay out their offsets in a 16-byte-aligned file. On opening the file, a reverse [7,4,3] junction walk checks its 4096-byte pages. Before searching, `where` also checks that the index belongs to the supplied catalogue. Version 2 records a digest of the ordered rows. For a version 1 file the command reconstructs the indexed placements once per invocation and compares them with the saved offsets and entries.

The 51 agreements provide independent comparisons on the available terms. They include cyclotomic values (A019320), primes with a given primitive root (A001122 and A001913), the order of 10 modulo n (A084680), and divisors of `10^k + 1` (A043292) and `2^k + 1` (A014657).

The 81 absent pairs are 69 different lists of terms: `reduction-track` gives the same list as `digit-sum` (proved; the pair is absent in bases 5, 6, 7, 10 and 12 and agrees with the catalogue in bases 2 and 3) and `class-number` the same as `alternating-sum` (Girstmair's theorem; the pair is absent in all seven). Those that come from the channels:

| rule | base 10 begins | what it is |
| :--- | :--- | :--- |
| `hidden-silence` | 39, 63, 69, 117, 129, 141, 177, 203, 207, 219, 259, 261, 273, 277, … | moduli with a factor written in the digits that complementary halves do not explain. `1/39 = 0.(025641)`, and `25641 = (x+1)(x²+x+1)(2x+1)` at `x = 10`. The first prime is 277 |
| `all-sounding` | 11, 21, 27, 31, 33, 37, 41, 43, 51, 53, 57, 67, 71, 79, … | moduli with no factor written in the digits at all |
| `silent-count` | 0, 1, 0, 0, 1, 3, 2, 0, 1, 0, 3, 0, 0, 0, 2, … | how many factors are written in the digits of 1/n, for n = 3, 7, 9, 11, 13, … |
| `alternating-sum` | 1, 1, 3, 5, 3, 5, 11, 5, 7, 13, 9, 3, 17, 9, 7, … | the magnitude of the alternating digit sum of 1/p divided by 11, for p = 7, 19, 23, 47, 59, 131, … It is the class number of discriminant −p |
| `complement` | bases 3, 5, 6, 7, 12 | moduli with complementary halves; catalogued for bases 2 and 10 only |

The first four are absent in all seven bases. The four base-10 lists above were also searched for on oeis.org on 1 December 2026 by their opening terms, and each returned no match.

`ABSENT` concerns only the supplied catalogue, terms and placements. A change of index or a restriction to coprime inputs could yield a match elsewhere. The search establishes neither novelty nor suitability for inclusion.

**Telling a sequence from its look-alike.** Two rules can agree for dozens of terms and then part, and a catalogue lists a few dozen terms. `diverge` compares two rules directly, with no catalogue:

```bash
python3 prism.py diverge alternating-sum class-number --base 10 --terms 150
python3 prism.py diverge half-turn no-fourth-root --base 5
```

```text
base 10: 'alternating-sum' and 'class-number' agree on all 150 terms compared. That is not a proof that they are the same.
base 5: 'half-turn' and 'no-fourth-root' agree for 53 terms and first differ at term 54: 449 against 457.
```

The first pair is the same sequence, by a theorem of K. Girstmair (1994): for a prime `p ≥ 7` congruent to 3 modulo 4 whose reciprocal has full period, the magnitude of the alternating digit sum is `(base + 1)` times a class number. The second pair is not the same. It is the pair the scan reports as tied when it has only listed terms, and settles when it has the long list. In the other bases the same two rules part sooner: at term 20 in base 2, 28 in base 3, 33 in base 10.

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
- **Extended Hamming codes and Fano planes.** Permuting eight positions gives 30 codes. [Six shared planes](CHECKED.md#what-can-two-relabelings-tell-us-together) identify two codes together. The permutations realize each matrix in `GL(4,2)` twice, with different inverse laws for even and odd permutations. The remainder operation on the 30 Fano planes gives three 2-cycles and four 6-cycles. [Full counts, transpositions and cross-incidence](CHECKED.md#the-lens).

`1 : 4 : 2 : 8` are the first four digits of 142857. The program states the limits of that itself, as tests that must pass: every six-step cycle of six things gives the same four numbers, so they belong to that class of move and do not single out the remainder order of 1/7; the other kind of order-six move gives `3 : 4 : 4 : 4`; and the sum 15 splits as `5 × 3` and as `7 + 8`, so continuing with `5, 7` is one of four available continuations (142857, 142858, 142837, 142838). The 5 is not typed in: sort the fifteen pairs of remainders by the ratio of their two members modulo 7, and ratio 2 or 4 gives two triangles (on 1, 2, 4 and on 3, 5, 6), ratio 3 or 5 gives the six steps of the division, in two alternating threes, and ratio 6 gives the three pairs that sum to 7. Those are five lines of three words. It is an exact count, with its choice shown. It is not a derivation of the number, and no physical claim is made.

## What is proved, quoted, computed, open

| Question | Where to check it |
|---|---|
| Can reweighting the digits reveal every channel? | [Try `001221`](proof/PROOF.md#every-weighting) in base three. `from prism import forced_silences` and `forced_silences("001221")` give `[2]`. Use the six adjacent pairs, including the last with the first, and nothing has to stay silent. |
| Does a constant sum of opposite digits force complements? | [§3](proof/PROOF.md#3-the-prism) gives the criterion. For `1/39` all sums are 6. Channel 1 distinguishes them from sums of 9. See also the binary obstruction, the unique equality $2d=2^d-2$ and the correction when a nonzero remainder becomes zero. |
| Can the top channel fall silent for a composite denominator? | §3.5a expresses it by carries. Try `1/190` in base seven. [Search limits](CHECKED.md#the-engine) distinguish exclusions by proof from individual checks. |
| What does hidden silence at a prime say about it? | Open. In decimal only 277 was found below 30000. [§3](proof/PROOF.md#3-the-prism) proves which silences persist at the same prime and period. |
| Which orders survive a change of base or a different group? | [Root conditions](proof/PROOF.md#4b-how-often-does-a-half-turn-coexist-with-a-root) and the [finite abelian group classification](proof/PROOF.md#4c-order-census-xor-mod-4-trichotomy-for-every-finite-abelian-group) are proved. [Formal comparisons](https://github.com/TheCosmicPattern/relational-distinction/blob/main/lean/CROSS_KERNEL_MAP.md) have their own scope. |
| Do all reduction tracks cycle? | [The proof](NOTE_reduction_tracks.md#when-the-base-and-increment-share-factors) includes additive escape and shared factors. The block's digit sum gives the length for the reciprocal construction. [The Collatz problem](https://github.com/TheCosmicPattern/collatz/blob/main/COLLATZ_COMBINED_CLOSURE.md#which-infinite-repeating-reports-are-actual-positive-integer-trajectories) has a different step. [Recovering an unknown radix](https://github.com/TheCosmicPattern/dossiers/blob/main/OPERATORS/OP_20_UNDERSCORE_BLANK_AND_SUBSCRIPT_SUPERSCRIPT_DOSSIER.md#can-irregular-spacing-observations-discern-the-radix-itself) needs the observed placements. |

[Corrections](CHANGES.md) · [Tested ranges](CHECKED.md) · [Every digit in the atlas](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#what-changes-when-every-digit-can-participate)

## Check it yourself

```bash
python3 prism.py selftest
python3 verification/verify_lens.py
python3 action_side.py selftest
```

The three commands include comparisons with cases in which the claimed result changes. GitHub runs them on pull requests and pushes to `main`. [The verification record](CHECKED.md) identifies the executable comparisons, handwritten calculations and historical evidence behind the examples.

## The OEIS data is not here

Supply your own catalogue files under the [OEIS End-User License](https://oeis.org/LICENSE). The `scan`, `index` and `where` commands require `--oeis stripped.gz`. Names are optional for the scan. The examples above use a separate cache directory for downloaded b-files and the generated index. [OEIS downloads](https://oeis.org/wiki/Download).

## Limits

- Orders are found by repeated multiplication, so a modulus in the millions is slow.
- Prime rules look below 60,000 and the channel rules below 4,000; a rule returns fewer terms than asked if it runs out.
- The catalogue search is by exact runs of terms. It does not try sign changes, shifts by a constant, or subsequences.
- A factor marked "composite, no factor below 200000" has not been factored further. Primality below 3.3 × 10^24 is proved; above that it is a strong test and says so.

## Licence and how this was made

[Apache-2.0](LICENSE). See [`NOTICE`](NOTICE).

The observation about 142857 and the prismatic normalization (the four integer channels for a six-step return, and the action-side table) are the author's. The code, proofs and pages here were written with an AI coding assistant under the author's direction, and checked by running and by hand as recorded in `CHECKED.md`; the author is solely responsible for the content.

[Explore connected scenes](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#what-changes-when-every-digit-can-participate) · [Workshop Root (`TheCosmicPattern`)](https://github.com/TheCosmicPattern/TheCosmicPattern)
