# What was checked, and how

Checked on `2026-12-01`, Python 3.9.6, against the OEIS dump dated 17 October 2026 (400,379 sequences). Each line is a claim on the front page, the command that produces it, and what was looked at by hand beyond the command passing.

| claim on the front page | command | by hand |
| :--- | :--- | :--- |
| The `scene 10 7` block | `python3 prism.py scene 10 7` | `9 × 11 × 111 × 91 = 999999`; `999999 / 7 = 142857`; `91 = 7 × 13` is the only factor holding a 7; `10^3 = 1000 = 142 × 7 + 6`, and 6 is `-1` modulo 7; `142 + 857 = 999`. |
| Bases 5, 6, 7, 12: the two lists agree for 53, 15, 17, 27 terms | `python3 prism.py diverge half-turn no-fourth-root --base 5` (and 6, 7, 12) | Output read for each base: term 54 is 449, term 16 is 97, term 18 is 113, term 28 is 193. |
| 449 is in the first list and not the second | `python3 prism.py selftest` | `448 = 2^6 × 7`. The order of 5 modulo 449 is 14, which is even. A unit is a fourth power modulo a prime `q` exactly when its `(q-1)/4`-th power is 1 (here `q ≡ 1 mod 4`); `(449-1)/4 = 112 = 14 × 8`, so `5^112 = 1`: a fourth root exists. No smaller prime has both an even order of 5 and a fourth root; that was listed and came back empty. |
| The power test for fourth roots is right | `python3 prism.py selftest` | It is compared there with trying every `x`, for every base up to 12 and every prime below 200. |
| A040106 is the catalogued "no fourth root of 5" sequence and lists fewer than 54 terms | read from the dump | Its name reads "Primes p such that x^4 = 5 has no solution mod p". It lists 47 terms, the last being 367. 449 is not among them. |
| 56 sequences: 40 `AGREES`, 10 `DIFFERENT`, 3 `AGREES_BRIEFLY`, 3 `ABSENT` | `python3 prism.py scan --oeis stripped.gz --names names.gz` | The last line of the run. Every `DIFFERENT` and `ABSENT` line was read. The three `DIFFERENT` lines for "half-turn" give terms 16, 18 and 28, the same as `diverge` gives without the catalogue. |
| The A-numbers named for the 40 | the same run, and the names file | Names read for A019320, A001122, A001913, A084680, A028416, A186635, A014663, A385220, A385192, A002326, A007733. |
| The three absent ones | the same run | "period" in base 2; "odd-period" in bases 6 and 7. The first twelve terms of the base 10 odd-period list were checked against known decimal periods: 1/3 has period 1, 1/31 has 15, 1/37 has 3, 1/41 has 5, 1/43 has 21, 1/53 has 13. |
| A long period does not hang | `python3 prism.py scene 10 97` | Returns at once. `Phi_32(10) = 10^16 + 1 = 353 × 449 × 641 × 1409 × 69857`, multiplied out by hand. `Phi_96(10)` is shown as 97 times an unfactored composite, which is what the program can honestly say. |
| Primality is proved below 3.3 × 10^24 | `python3 prism.py selftest` | The bound is the published one for the first thirteen primes as Miller–Rabin witnesses. The self-test includes a Carmichael number (561), a strong pseudoprime to bases 2, 3, 5 and 7 (3215031751), a Mersenne prime (`2^61 - 1`) and a Mersenne composite (`2^67 - 1`). |
| A base that is a square has no full-period primes | `python3 prism.py selftest` | A square has order at most `(p-1)/2` modulo any odd prime `p`, so it can never have order `p-1`. |

## Not checked

- Whether the three absent sequences are in the OEIS today. The dump is dated; the live catalogue was not consulted.
- Whether any pair of rules that `diverge` reports as agreeing on every term compared is in fact the same sequence. Agreement is reported as agreement.
- Timing on any machine but this one.
