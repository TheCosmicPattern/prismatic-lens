# repetend-prism

Split a repeating expansion into the parts that make it, generate integer sequences from those parts, and find out whether each one is already in the OEIS — or only looks as if it is.

One Python file, standard library only, exact integers throughout.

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
```

That is the whole of why 1/7 = 0.142857142857… behaves as it does: the block has length 6 because 10 has order 6 modulo 7; `999999` splits into four cyclotomic factors, one for each divisor of 6, and the 7 sits in exactly one of them; and `142 + 857 = 999` because `10^3` is `-1` modulo 7. Any base and any modulus with no common factor work the same way.

## What it is for

Three things, in order of how much they are worth.

**1. Telling a sequence from its look-alike.** Two integer sequences with different definitions can agree for dozens of terms. A catalogue lists a few dozen terms. So a search by terms can report "already known" for a sequence that is not there. This tool compares two rules directly, as far as you ask:

```bash
python3 prism.py diverge half-turn no-fourth-root --base 5
```

```text
base 5: 'half-turn' and 'no-fourth-root' agree for 53 terms and first differ at term 54: 449 against 457.
```

"Primes for which the order of 5 is even" and "primes for which `x^4 = 5` has no solution" list the same 53 primes and then part: 449 is in the first list and not the second. The second is catalogued (A040106). A search of its listed terms finds no difference, because it lists fewer than 54.

| base | the two lists agree for | first prime in one and not the other |
| ---: | ---: | ---: |
| 5 | 53 terms | 449 |
| 6 | 15 terms | 97 |
| 7 | 17 terms | 113 |
| 12 | 27 terms | 193 |

All four are in the self-test.

**2. Confronting a rule with the catalogue.** Give it a local copy of the OEIS term dump and it generates each rule's sequence in each base and lays it beside every catalogued sequence that shares a run of ten terms with it:

```bash
python3 prism.py scan --oeis stripped.gz --names names.gz
```

Against the OEIS dump of 17 October 2026 (400,379 sequences), eight rules in bases 2, 3, 5, 6, 7, 10 and 12 gave 56 sequences:

| verdict | count | what it means |
| :--- | ---: | :--- |
| `AGREES` | 40 | a catalogued sequence matches on every term that could be compared, twenty or more |
| `DIFFERENT` | 10 | the nearest catalogued sequence shares an opening run and then differs; the term is given |
| `AGREES_BRIEFLY` | 3 | matches exist but on too few terms to mean anything |
| `ABSENT` | 3 | no catalogued sequence contains ten consecutive terms of it |

The 40 are the check that the arithmetic is right: cyclotomic values at each base (A019320 and its neighbours), primes with a given primitive root (A001122, A001913, …), the order of 10 modulo n (A084680), primes whose decimal period is even (A028416) or odd (A186635).

The three absent ones: the order of 2 modulo n with 0 where it is undefined, which the catalogue holds under other conventions (A002326, A007733); and the primes for which the order of 6, and of 7, is odd. The catalogue has that last sequence for 2, 3, 5 and 10 (A014663, A385220, A385192, A186635).

**3. Seeing the structure.** `scene` is a teaching aid. Try `python3 prism.py scene 10 13`, `scene 2 31`, `scene 10 97`.

## What the verdicts do not mean

- **`AGREES` is not "the same sequence".** It means every comparable term matched. The table above exists because that is not enough: in base 5 the scan reports `AGREES` with A040106, and `diverge` shows they part at term 54.
- **`ABSENT` is not "new".** It means absent from the dump you supplied, under a search for ten consecutive terms starting from one of the first four. A sequence can be present under a transformation this search does not try, and an absent sequence may simply be of no interest. The absent ones found so far are siblings of entries that exist for other bases.
- **A factor marked "composite, no factor below 200000"** has not been factored further. Primality of anything below 3.3 × 10^24 is proved; above that it is a strong test and says so.

## The rules

```bash
python3 prism.py rules
```

Each rule is one sentence and one function; nothing is fitted to a target. Adding one is adding an entry to `RULES` in `prism.py`.

## The OEIS data is not here

This repository contains none of it, and must not: it is governed by the [OEIS End-User License](https://oeis.org/LICENSE). Download `stripped.gz` and `names.gz` from [oeis.org/wiki/Download](https://oeis.org/wiki/Download) and pass their paths. Everything except `scan` runs without them.

## Check it

```bash
python3 prism.py selftest
```

Every statement in the self-test is followed by a case it must fail on. [`CHECKED.md`](CHECKED.md) lists each claim on this page with the command that produces it and what was checked by hand.

## Limits

- Orders are found by repeated multiplication, so a modulus in the millions is slow.
- Prime rules look for primes below 60,000 and return fewer terms than asked if there are no more.
- The catalogue search is by exact runs of terms. It does not try sign changes, shifts by a constant, or subsequences.

## Licence and how this was made

[Apache-2.0](LICENSE). See [`NOTICE`](NOTICE).

This grew out of an earlier look at the number 142857. The code and this page were written with an AI coding assistant under the author's direction and checked by running; the author is solely responsible for the content.
