# Prismatic Lens — Digits, Carries, Cyclotomic Channels & Competing Sequence Rules

> **Navigation:** [`TheCosmicPattern`](https://github.com/TheCosmicPattern/TheCosmicPattern) › [Scene Atlas: Every digit participating](https://github.com/TheCosmicPattern/TheCosmicPattern/blob/main/ATLAS.md#what-changes-when-every-digit-can-participate) › **`prismatic-lens`** · [`proof/PROOF.md`](proof/PROOF.md) · [`CHECKED.md`](CHECKED.md) · [`NOTE_reduction_tracks.md`](NOTE_reduction_tracks.md) · Peers: [`collatz`](https://github.com/TheCosmicPattern/collatz) · [`dossiers`](https://github.com/TheCosmicPattern/dossiers) · [`Rubicon`](https://github.com/TheCosmicPattern/Rubicon) · [`relational-distinction`](https://github.com/TheCosmicPattern/relational-distinction)

A digit is a reading of a relation among the numerator, denominator, radix and carry. Changing those conditions can distinguish rules that agree under the original reading; the radix is a participant, not a privileged foundation.

**Two sequence rules agree for `53` terms and then diverge at term `54` (`449` vs. `457`), and on `1/7 = 0.(142857)` integer channels separate the polynomial factor `111` from the radix-carry factor `11`.** This zero-dependency Python `3.9+` exact-integer toolkit follows the remainder orbit rather than treating printed digits as the object itself — covering arbitrary-base repeating expansions, cyclotomic channels, permutation actions (`S_8`, `GL(4,2)`, 30 Fano planes), and content-addressed OEIS archive searches.

---

## Outstanding Findings

Every theorem and finite count below is verified directly by `prism.py selftest`, `verification/verify_lens.py`, and `action_side.py selftest`:

| Finding | Bottom-Line Verified Result | Verification | Source |
|---|---|---|---|
| **53-Term Look-Alike Divergence** | `half-turn` and `no-fourth-root` agree for **`53` terms** in base `5` before splitting at term **`54` (`449` vs. `457`)** — showing why finite catalogue prefixes produce ties (`0` remaining after long-list fetch) while searching their residual as its own sequence. | Exact CLI (`prism.py diverge`) + `133`-verdict scan | [`CHECKED.md`](CHECKED.md#the-sequences) · [`proof/PROOF.md`](proof/PROOF.md#4a-a-relation-the-scan-surfaced) |
| **Polynomial vs. Carry Factor Separation & Binary/Hex Plane-A Blind Spot** | On `1/7 = 0.(142857)`, integer channels show `111 = 3·37` divides the digit polynomial itself (`channel 3` silent) while `11` enters purely via radix carrying; **every power-of-two radix** (`2, 4, 8, 16, 256, 2^k`) obeys $2^k \bmod 7 \in \{1, 2, 4\} = A$ (trapped on Fano Plane $A$, paired with the **base-`2` pointwise affine Midy barrier** for every $h \ge 2$), whereas decimal $10 \equiv 3 \pmod 7$ swaps reciprocal planes $A \leftrightarrow B$ ($A \cap B = \{0, 127\}$, `42 = 21 + 21`) and $x^2$ restores full rank across $b \ge 3$; Desarguesian saturation $2d = 2^d - 2$ closes **uniquely at $d = 3$** (`14 ∤ 8` at $d = 4$). | Exact proofs (`Thms 1–2`, `§3.9–3.11`) + `verify_lens.py` (`13a–13f`) + Lean 4 | [`proof/PROOF.md`](proof/PROOF.md#3-the-prism) · [Three-Axis De-Centering (`§3.11`)](proof/PROOF.md#311-three-axis-de-centering-mask-61-conservation-and-composite-terminal-kernel-k_n) |
| **Five Structured Nulls, Mask 61 & Universal Order-Census XOR Trichotomy** | Apparent projection zeros relocate state rather than erasing it ($\text{Visible }(d_j, \Sigma) \oplus \text{Relocated }(c_j, \Delta, z) = \text{Exact State}$): **Mask 61** places $100\%$ of state in carries $c = (2,\dots,2)$ behind $d_{\mathrm{vis}} = (0,\dots,0)$, composite readouts carry the exact terminal kernel $[r \in K_N \wedge r \ne 0]$, and for **every** finite abelian group $G$, $X(G) = \bigoplus_k T_G(k)$ is odd when $|G|$ is odd, **`0` iff $\mathrm{Syl}_2(G) \cong C_2$**, and **`≡ 2 (mod 4)` whenever $|\mathrm{Syl}_2(G)| \ge 4$** (with $\varphi(n)/\lambda(n)$ driving $\Omega_{21}(2) = 2 \implies X(21) = 6$). | Exact proofs (`§3.10–3.11`, `§4c`) + `verify_lens.py` (`13b–13f`) + Lean 4 | [`proof/PROOF.md`](proof/PROOF.md#4c-order-census-xor-mod-4-trichotomy-for-every-finite-abelian-group) |
| **133-Setting Multi-Base Sequence Scan** | Across `19` parameter-free rules × `7` bases (`2, 3, 5, 6, 7, 10, 12`) against `396,373` OEIS entries, `51` agree (including Girstmair class-number identities across `176` base–prime pairs) and **`81` (`69` distinct lists)** are absent — including `hidden-silence`, whose only base-10 prime below `30,000` is **`277`**. | Exhaustive exact scan + dated record | [`CHECKED.md`](CHECKED.md#the-sequences) |
| **All-Start Reduction Fate & `GL(4,2)` / Fano Action** | `track_scene(x,b,y)` classifies cycle vs. certified additive escape for **every** positive integer start including shared factors (`cyclic_track_states(x,b)` enumerates cycles directly); `S_8` on 30 extended Hamming codes doubly realizes all **`20,160`** matrices of `GL(4,2)`, with shift-invariant Fano cross-incidence **`BBᵀ = 4I + 11J`**. | Exact proofs + `action_side.py selftest` | [`NOTE_reduction_tracks.md`](NOTE_reduction_tracks.md#when-the-base-and-increment-share-factors) · [`action_side.py`](action_side.py) |

**Cross-repository context:** The exact all-start classification in [`NOTE_reduction_tracks.md`](NOTE_reduction_tracks.md) contrasts sharply with [repeating parity reports in `collatz`](https://github.com/TheCosmicPattern/collatz/blob/main/COLLATZ_COMBINED_CLOSURE.md#which-infinite-repeating-reports-are-actual-positive-integer-trajectories) where universal termination remains open; the unknown radix itself can even be recovered from [partial digit-spacing records in `dossiers`](https://github.com/TheCosmicPattern/dossiers/blob/main/OPERATORS/OP_20_UNDERSCORE_BLANK_AND_SUBSCRIPT_SUPERSCRIPT_DOSSIER.md#can-irregular-spacing-observations-discern-the-radix-itself); and the `[7,4,3]` uniqueness, `1/21` gcd-vs.-retained-factor split, sum-`999` failing twin, and shift-invariant Fano identity `BBᵀ = 4I + 11J` are formalized in [`relational-distinction`](https://github.com/TheCosmicPattern/relational-distinction) (bare-`Init` Lean 4 core · [`CROSS_KERNEL_MAP.md`](https://github.com/TheCosmicPattern/relational-distinction/blob/main/lean/CROSS_KERNEL_MAP.md)). Finite-term agreement is never a proof of identity, and a catalogue miss is never a novelty claim ([`proof/PROOF.md`](proof/PROOF.md) · [`CHECKED.md`](CHECKED.md) · [`CHANGES.md`](CHANGES.md)).

Reproduce the base-5 split with `python3 prism.py diverge half-turn no-fourth-root --base 5`, then run the base-10 `1/7` scene:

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

Silence guarantees a factor in the digit polynomial; sounding does not decide whether its evaluated factor divides the integer. Even each channel separately admitting an integral carry does not guarantee [one integer carry across all channels](proof/PROOF.md#33a-separate-integral-carry-solutions-need-not-assemble-into-an-integral-cyclic-carry). For six decimal places the separate tests miss two seam classes (333333 and 666666 modulo 999999). And the silence is not a feature of the numerals: the remainders `1 3 2 6 4 5` have exactly the same silent channels as the digits (proved), so it belongs to the order in which the division walks. That order depends only on the base modulo 7, so bases 3, 10, 17 and 24 all show 1/7 the same silences, with different numerals: in base 17 the digits are `2 7 4 14 9 12`, the old digits plus the remainders. It works for any base and any modulus with no common factor: try `scene 10 13`, `scene 10 23`, `scene 10 39`, `scene 2 73`.

## The Hamming scaffold and cyclotomic alignments

The binary Hamming code with `r = 3` check bits has length `n = 2^r − 1 = 7`, `k = n − r = 4` data bits, and radix `b = n + r = 10`. At `r = 3`:

```text
   9 = r²            11 = n + k           111 = r(2^k + nr)           91 = n(2n − 1)
   142857 = r³ (n + k)(2n − 1)(2^k + nr) = 27 × 11 × 13 × 37
```

- **Proved (Theorem 1).** For any positive integer `r`, put `n = 2^r − 1`, `k = n − r`, `b = n + r`. Each of the last three identities above, and the factorization of the block, holds at `r = 3` and at no other `r`, with no primality assumed. The first identity holds at `r = 1, 2, 3`. ([`proof/PROOF.md`](proof/PROOF.md), Theorem 1.)
- **Proved (Theorem 2).** `857 − 142 = 5 × 143` and `1/7 − 142/999 = 5/6993`. The factor `5` equals `n − 2` in every base whenever the halves are complements; it equals `b / 2` only at `r = 3`.
- **Scope.** Once those expressions are fixed, `r = 3` is the unique positive integer where they hold. The grammar itself is not unique to `142857`: fourteen integers between `100000` and `200000` factor into expressions from the same scaffold (`111111` among them), as checked by `verify_lens.py`. Revision history lives in [`CHANGES.md`](CHANGES.md).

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

The scan tries probes beginning at each of the first four rule terms and compares every matching placement in the catalogue. A match at one of the first four catalogue terms can leave the result undecided even with little evidence. A later start needs enough informative matching terms to count toward agreement. The information calculation uses the frequencies of the matched values among the rule's own terms. Constant rules receive their own verdict. One catalogue entry can also agree with two rules that differ elsewhere, producing a tie. The [worked cases](CHECKED.md#the-sequences) show how a second placement or a longer list can change the answer.

The [dated comparison record](CHECKED.md#the-sequences) gives the catalogue editions, exact counts, individual counterexamples, long-list requests, and tests. Finite comparisons identify disagreements at particular terms; agreement across available terms can still end at a later term.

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

**What `ABSENT` does not mean.** It does not mean new, and it does not mean interesting. It means that in the copy searched no sequence was found to be this one. A sequence can be present under a transformation the search does not try, such as a coprime restriction or index shift. Whether any of these belongs in the OEIS is a judgement for its editors.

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
- **Extended Hamming codes under `S_8` and the 30 Fano planes (`s8_realization`, `fano_remainder_action`).** Permutations of the 30 extended codes realize the 20,160 matrices of `GL(4,2)` twice, with different inverse laws in the even and odd cases. The 28 transpositions realize the 28 non-degenerate alternating forms. The remainder operation on the Fano planes has three 2-cycles and four 6-cycles; its two shift-invariant planes have cross-incidence relation `B B^T = 4I + 11J`. [Full counts, inverse laws and failing twins](CHECKED.md#the-lens).

`1 : 4 : 2 : 8` are the first four digits of 142857. The program states the limits of that itself, as tests that must pass: every six-step cycle of six things gives the same four numbers, so they belong to that class of move and do not single out the remainder order of 1/7; the other kind of order-six move gives `3 : 4 : 4 : 4`; and the sum 15 splits as `5 × 3` and as `7 + 8`, so continuing with `5, 7` is one of four available continuations (142857, 142858, 142837, 142838). The 5 is not typed in: sort the fifteen pairs of remainders by the ratio of their two members modulo 7, and ratio 2 or 4 gives two triangles (on 1, 2, 4 and on 3, 5, 6), ratio 3 or 5 gives the six steps of the division, in two alternating threes, and ratio 6 gives the three pairs that sum to 7. Those are five lines of three words. It is an exact count, with its choice shown. It is not a derivation of the number, and no physical claim is made.

## What is proved, quoted, computed, open

| | status |
| :--- | :--- |
| The five identities hold together only at `r = 3`; the halves theorem; which cyclic numbers inherit 7, 13 and 37 | proved, [`proof/PROOF.md`](proof/PROOF.md) §1–2a |
| Which channels reveal complementary halves? For a period of length `2h`, silence on every channel `d > 1` dividing `h` means the opposite digit sums are constant. Channel 1 gives their total. For decimal `1/7` they are 9, 9, 9. For `1/39` they are 6, 6, 6. Only the first has decimal complements. The same section connects vanishing to polynomial divisibility, treats the top channel at prime moduli, computes channel ranks, proves the base-2 pointwise Midy de-nulling barrier (`§3.9`), constructs unbounded-order witness primes (`§3.10`), and proves Three-Axis De-Centering (binary/hex Plane-A trap, Desarguesian `d = 3` uniqueness, Mask 61 carry conservation, and composite terminal kernel `K_N`, `§3.11`). | proved, [§3](proof/PROOF.md#3-the-prism) |
| Universal finite-abelian order-census XOR mod-4 trichotomy ($X(G) = 0 \iff \mathrm{Syl}_2(G) \cong C_2$) | proved, [§4c](proof/PROOF.md#4c-order-census-xor-mod-4-trichotomy-for-every-finite-abelian-group) |
| The length of a reduction track is the digit sum of the block | proved, [`NOTE_reduction_tracks.md`](NOTE_reduction_tracks.md) |
| The magnitude of channel 2 is `(base + 1) × h(−p)` for these full-period primes | Girstmair’s theorem. Check 11d also verifies the starting sign in 176 base–prime combinations covering 64 distinct primes in seven bases. |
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
