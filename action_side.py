#!/usr/bin/env python3
"""action_side -- the same prism, applied to a move instead of to digits.

Dividing 1 by 7 in base 10 visits the remainders 1, 3, 2, 6, 4, 5 and comes
back to 1. Read as a move of six things, that is the six-step cycle
1 -> 3 -> 2 -> 6 -> 4 -> 5 -> 1.

Six things have fifteen pairs. Label the six things with the 4-bit words
0000, 0001, 0010, 0100, 1000, 1111 and label each pair with the XOR of its two
ends: the fifteen pairs are then exactly the fifteen non-zero 4-bit words, and
moving the six things moves the words by a linear map T. This program builds T
from the remainder order and counts, exactly, how it moves seven kinds of
object made from those words:

  words       the 15 non-zero words w
  readers     the 15 non-zero parity checks r (r reads w as the parity of r AND w)
  lenses      the 28 non-degenerate alternating forms B on the words
  contacts    the 105 pairs (w, r) where r reads w as 0
  sections    the 120 pairs (w, r) where r reads w as 1
  flags       the 420 pairs (w, B)
  settings    the 3360 triples (w, B, p) with B(p, w) = 1

For each it prints the cycle lengths and the prism signature (prism.signature):
how much of the object each of the channels 1, 2, 3, 6 holds.

    python3 action_side.py            the table for the remainder order of 1/7
    python3 action_side.py selftest   every statement, each with a failing twin

Standard library only. Everything here is finite and exhaustive: no sampling.
"""
from __future__ import annotations

import sys
from itertools import combinations, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))      # isolated mode (-I) still finds prism.py
from prism import cycle_lengths, divisors, scene, signature, totient  # noqa: E402

LABEL = {1: 0b0000, 2: 0b0001, 3: 0b0010, 4: 0b0100, 5: 0b1000, 6: 0b1111}
PAIRS = list(combinations(range(4), 2))
WORDS = list(range(1, 16))


def reads(r: int, w: int) -> int:
    return bin(r & w).count("1") & 1


def linear_map(move: dict[int, int]):
    """The linear map on 4-bit words induced by a move of the six labelled
    things, as (images of 0001, 0010, 0100, 1000; the map)."""
    image = {LABEL[i] ^ LABEL[j]: LABEL[move[i]] ^ LABEL[move[j]] for i, j in combinations(range(1, 7), 2)}
    basis = [image[1], image[2], image[4], image[8]]

    def T(v: int) -> int:
        out = 0
        for bit in range(4):
            if v >> bit & 1:
                out ^= basis[bit]
        return out
    if len(image) != 15 or any(T(v) != image[v] for v in image):
        raise ValueError("the move does not act linearly on the pair labels")
    return basis, T


def form(co: tuple, x: int, y: int) -> int:
    s = 0
    for c, (i, j) in zip(co, PAIRS):
        if c:
            s ^= ((x >> i & 1) & (y >> j & 1)) ^ ((x >> j & 1) & (y >> i & 1))
    return s


LENSES = [co for co in product((0, 1), repeat=6)
          if all(any(form(co, x, y) for y in WORDS) for x in WORDS)]


def carriers(T) -> dict[str, list[int]]:
    """Cycle lengths of T on each of the seven kinds of object."""
    back = {T(v): v for v in range(16)}

    def move_reader(r: int) -> int:                 # r becomes r after undoing T
        return sum(1 << bit for bit in range(4) if reads(r, back[1 << bit]))

    def move_lens(co: tuple) -> tuple:
        return tuple(form(co, back[1 << i], back[1 << j]) for i, j in PAIRS)
    contacts = [(w, r) for w in WORDS for r in WORDS if reads(r, w) == 0]
    sections = [(w, r) for w in WORDS for r in WORDS if reads(r, w) == 1]
    flags = [(w, co) for w in WORDS for co in LENSES]
    settings = [(w, co, p) for w in WORDS for co in LENSES for p in WORDS if form(co, p, w) == 1]
    return {
        "words": cycle_lengths({w: T(w) for w in WORDS}),
        "readers": cycle_lengths({r: move_reader(r) for r in WORDS}),
        "lenses": cycle_lengths({co: move_lens(co) for co in LENSES}),
        "contacts": cycle_lengths({x: (T(x[0]), move_reader(x[1])) for x in contacts}),
        "sections": cycle_lengths({x: (T(x[0]), move_reader(x[1])) for x in sections}),
        "flags": cycle_lengths({x: (T(x[0]), move_lens(x[1])) for x in flags}),
        "settings": cycle_lengths({x: (T(x[0]), move_lens(x[1]), T(x[2])) for x in settings}),
    }


def table(move: dict[int, int]) -> dict:
    basis, T = linear_map(move)
    c = carriers(T)
    sig = {name: signature(lengths, 6) for name, lengths in c.items()}
    return {"basis": basis, "T": T, "cycles": c, "signature": sig,
            "delta": [sig["sections"][d] - sig["contacts"][d] for d in (1, 2, 3, 6)]}


def remainder_move(b: int = 10, n: int = 7) -> dict[int, int]:
    orbit = scene(b, n)["orbit"]
    return {orbit[i]: orbit[(i + 1) % len(orbit)] for i in range(len(orbit))}


def rotate_complement_step(word: int, width: int) -> int:
    """On `width`-bit words: rotate one place, then complement every bit.

    For width = 3 on the non-zero words 1..6, rotating left by 1 doubles
    modulo 7 and complementing subtracts from 7, giving multiplication by -2
    modulo 7 (the inverse of the base-10 remainder order 1 -> 3 -> 2 -> 6 -> 4 -> 5 -> 1,
    and directly the base-5 remainder order 1 -> 5 -> 4 -> 6 -> 2 -> 3 -> 1)."""
    mask = (1 << width) - 1
    rot = ((word << 1) | (word >> (width - 1))) & mask
    return rot ^ mask


def rotate_complement_cycles(width: int) -> int:
    """Number of cycles of 'rotate one place, then complement every bit' on all
    2^width `width`-bit words, by Burnside's lemma.

    - Even `width`: the move has order `width`, and every power k fixes
      2^gcd(width, k) words, giving the binary necklace count (A000031):
      (1 / width) * sum_{d | width} phi(width / d) * 2^d.
    - Odd `width`: the move has order 2 * width; odd powers fix no word (an
      odd-length rotation orbit cannot absorb an odd number of bit flips),
      while even powers fix 2^gcd(width, k) words, giving half the necklace
      count (A000013): (1 / (2 * width)) * sum_{d | width} phi(width / d) * 2^d.

    For width = 1, 2, 3, 4, 5, 6, 7, 8 this gives 1, 3, 2, 6, 4, 14, 10, 36."""
    if width < 1:
        raise ValueError("width must be at least 1")
    total = sum(totient(width // d) * (1 << d) for d in divisors(width))
    denom = width if width % 2 == 0 else 2 * width
    assert total % denom == 0
    return total // denom


def _profile(lengths: list[int]) -> str:
    return ", ".join(f"{lengths.count(L)} of length {L}" for L in sorted(set(lengths)))


def show() -> None:
    move = remainder_move()
    t = table(move)
    print("remainders of 1/7 in base 10:", " -> ".join(map(str, scene(10, 7)["orbit"])), "-> 1")
    print("induced map on 4-bit words, images of 0001, 0010, 0100, 1000:",
          ", ".join(format(v, "04b") for v in t["basis"]))
    print(f"\n{'object':<10}{'count':>6}   {'channels 1 : 2 : 3 : 6':<24} cycles")
    for name, lengths in t["cycles"].items():
        s = t["signature"][name]
        print(f"{name:<10}{sum(lengths):>6}   {' : '.join(str(s[d]) for d in (1, 2, 3, 6)):<24} {_profile(lengths)}")
    print("\nsections minus contacts, channel by channel:", " : ".join(map(str, t["delta"])),
          f"  (sum {sum(t['delta'])})")
    print("These are counts of a finite action. They are not a physical claim, and the\n"
          "order six is an order of steps, not a clock.")


def selftest() -> int:
    bad = False

    def expect(label: str, ok: bool) -> None:
        nonlocal bad
        bad = bad or not ok
        print(f"  {'ok     ' if ok else 'BROKEN '} {label}")

    move = remainder_move()
    t = table(move)
    T = t["T"]
    expect("the remainder order of 1/7 is the six-step cycle 1 3 2 6 4 5",
           scene(10, 7)["orbit"] == [1, 3, 2, 6, 4, 5] and cycle_lengths(move) == [6])
    expect("its map on words has images 1101, 0011, 1010, 0010, as recorded in the source notes",
           t["basis"] == [0b1101, 0b0011, 0b1010, 0b0010])
    six = lambda v: T(T(T(T(T(T(v))))))
    expect("the map has order six and fixes no non-zero word",
           all(six(v) == v for v in WORDS) and all(T(v) != v for v in WORDS)
           and any(T(T(T(v))) != v for v in WORDS) and any(T(T(v)) != v for v in WORDS))
    q = lambda v: T(T(v)) ^ T(v) ^ v
    expect("T^2 + T + 1 is not zero and its square is: the minimal polynomial is (x^2 + x + 1)^2",
           any(q(v) for v in WORDS) and all(q(q(v)) == 0 for v in WORDS))
    expect("there are 28 lenses; 105 contacts and 120 sections make up all 225 word-reader pairs",
           len(LENSES) == 28 and sum(t["cycles"]["contacts"]) == 105 and sum(t["cycles"]["sections"]) == 120)
    expect("cycles: words and readers 3, 6, 6; lenses 1, 1, 2, 2, 2, 2, 3, 3, 6, 6; contacts three 3s and sixteen 6s; "
           "sections twenty 6s; flags eight 3s and sixty-six 6s; settings 560 sixes",
           t["cycles"]["words"] == [3, 6, 6] == t["cycles"]["readers"]
           and t["cycles"]["lenses"] == [1, 1, 2, 2, 2, 2, 3, 3, 6, 6]
           and t["cycles"]["contacts"] == [3] * 3 + [6] * 16 and t["cycles"]["sections"] == [6] * 20
           and t["cycles"]["flags"] == [3] * 8 + [6] * 66 and t["cycles"]["settings"] == [6] * 560)
    want = {"words": (3, 2, 6, 4), "readers": (3, 2, 6, 4), "lenses": (10, 6, 8, 4), "contacts": (19, 16, 38, 32),
            "sections": (20, 20, 40, 40), "flags": (74, 66, 148, 132), "settings": (560, 560, 1120, 1120)}
    expect("signatures: words 3:2:6:4, lenses 10:6:8:4, contacts 19:16:38:32, sections 20:20:40:40, "
           "flags 74:66:148:132, settings 560:560:1120:1120",
           all(tuple(t["signature"][k][d] for d in (1, 2, 3, 6)) == v for k, v in want.items()))
    expect("sections minus contacts is 1 : 4 : 2 : 8, and 1 + 4 + 2 + 8 = 15 = 120 - 105",
           t["delta"] == [1, 4, 2, 8] and sum(t["delta"]) == 15 == 120 - 105)
    other = table({1: 2, 2: 3, 3: 4, 4: 5, 5: 6, 6: 1})
    expect("any other six-step cycle of the six things gives the same table: the remainder order is one of 120 such "
           "cycles, and the table does not single it out",
           other["signature"] == t["signature"] and other["delta"] == [1, 4, 2, 8])
    twin = table({1: 2, 2: 3, 3: 1, 4: 5, 5: 4, 6: 6})
    expect("twin: the other kind of order-six move (a 3-cycle with a 2-cycle) fixes a word and gives 3 : 4 : 4 : 4",
           twin["delta"] == [3, 4, 4, 4] and 1 in twin["cycles"]["words"])
    # The five lines are not typed in: they come from sorting the fifteen pairs of
    # remainders by the ratio of their two members modulo 7.
    ratio = lambda c: {frozenset((s, c * s % 7)) for s in range(1, 7)}
    squares = {s * s % 7 for s in range(1, 7)}                       # {1, 2, 4}
    others = set(range(1, 7)) - squares                              # {3, 5, 6}
    triangle_a = {e for e in ratio(2) if e <= squares}
    triangle_b = {e for e in ratio(2) if e <= others}
    leaving_a = {frozenset((s, 3 * s % 7)) for s in squares}         # division steps out of {1, 2, 4}
    leaving_b = {frozenset((s, 3 * s % 7)) for s in others}          # division steps out of {3, 5, 6}
    opposite = ratio(6)                                              # s with 7 - s
    expect("sorted by the ratio of their two remainders modulo 7, the fifteen pairs are: ratio 2 or 4, two triangles, on "
           "{1, 2, 4} and on {3, 5, 6}; ratio 3 or 5, the six steps of the division; ratio 6, the three pairs s and 7 - s",
           squares == {1, 2, 4} and ratio(2) == ratio(4) and ratio(3) == ratio(5)
           and ratio(3) == {frozenset((a, move[a])) for a in move}
           and (len(ratio(2)), len(ratio(3)), len(opposite)) == (6, 6, 3)
           and len(ratio(2) | ratio(3) | opposite) == 15
           and opposite == {frozenset((1, 6)), frozenset((2, 5)), frozenset((3, 4))})
    orbit, digs = scene(10, 7)["orbit"], scene(10, 7)["digits"]
    expect("the remainders 1, 2, 4 emit the digits 1, 2, 5 and the remainders 3, 5, 6 emit 4, 7, 8: the alternate "
           "positions of 142857",
           sorted(d for s, d in zip(orbit, digs) if s in squares) == [1, 2, 5]
           and sorted(d for s, d in zip(orbit, digs) if s in others) == [4, 7, 8]
           and [s in squares for s in orbit] == [True, False] * 3)
    line = lambda edges: frozenset(LABEL[min(e)] ^ LABEL[max(e)] for e in edges)
    spread = [line(x) for x in (triangle_a, triangle_b, leaving_a, leaving_b, opposite)]
    expect("twin: ratio 3 taken whole is six pairs, not a line; it is the two halves, steps out of {1, 2, 4} and steps "
           "out of {3, 5, 6}, that are lines",
           len(line(ratio(3))) == 6 and len(line(leaving_a)) == 3 == len(line(leaving_b)))
    xor3 = lambda s: 0 if len(s) != 3 else list(s)[0] ^ list(s)[1] ^ list(s)[2]
    expect("those five sets of three pairs are five lines of words (each XORs to zero), together they are all "
           "fifteen words, and T carries the five lines to one another: 15 = 5 x 3",
           all(xor3(s) == 0 for s in spread) and len(frozenset().union(*spread)) == 15
           and all(frozenset(T(v) for v in s) in spread for s in spread))
    expect("each word is read as 0 by seven readers and as 1 by eight: 15 = 7 + 8",
           all(sum(1 for r in WORDS if reads(r, w) == 0) == 7 for w in WORDS))
    zeros = {sum(1 for r in WORDS if reads(r, w) == 0) for w in WORDS}
    ones = {sum(1 for r in WORDS if reads(r, w) == 1) for w in WORDS}
    per_line = {len(s) for s in spread}
    firsts = "".join(map(str, t["delta"]))
    readings = {int(f"{firsts}{x}{y}") for x in (len(spread), *per_line) for y in (*zeros, *ones)}
    expect("so 1, 4, 2, 8 can be continued by one of the two factors of 15 counted above (5 lines, or 3 words to a line) "
           "and one of its two parts (7 readers, or 8): four readings, 142857, 142858, 142837, 142838, each built here "
           "from the counted numbers. Choosing 5 and 7 is a choice; nothing computed here makes it the only one",
           (len(spread), per_line, zeros, ones) == (5, {3}, {7}, {8})
           and readings == {142857, 142858, 142837, 142838})
    # The remainder order named as a bit move: rotate one place, then complement every bit (x -> -2x mod 7 on 3-bit words)
    expect("on 3-bit words 1..6, rotate one place then complement is multiplication by -2 mod 7 (the inverse of "
           "1 -> 3 -> 2 -> 6 -> 4 -> 5 -> 1, and directly the base-5 remainder order of 1/7)",
           all(rotate_complement_step(x, 3) == (-2 * x) % 7 for x in range(1, 7))
           and all(rotate_complement_step(move[x], 3) == x for x in range(1, 7))
           and scene(5, 7)["orbit"] == [1, 5, 4, 6, 2, 3])
    direct_counts = [len(cycle_lengths({w: rotate_complement_step(w, n) for w in range(1 << n)})) for n in range(1, 13)]
    burnside_counts = [rotate_complement_cycles(n) for n in range(1, 13)]
    expect("Burnside cycle count of rotate-then-complement on n-bit words matches direct enumeration for n = 1..12 "
           "and begins 1, 3, 2, 6, 4, 14, 10, 36 (odd terms A000013, even terms A000031)",
           direct_counts == burnside_counts
           and burnside_counts[:8] == [1, 3, 2, 6, 4, 14, 10, 36])
    pure_rot_counts = [
        len(cycle_lengths({w: ((w << 1) | (w >> (n - 1))) & ((1 << n) - 1) for w in range(1 << n)}))
        for n in range(1, 9)
    ]
    expect("twin: pure rotation without complement gives A000031 at odd n too (2, 3, 4, 6, 8, 14, 20, 36), "
           "double rotate-then-complement at every odd width",
           pure_rot_counts == [2, 3, 4, 6, 8, 14, 20, 36]
           and all(pure_rot_counts[n - 1] == 2 * burnside_counts[n - 1] for n in (1, 3, 5, 7))
           and all(pure_rot_counts[n - 1] == burnside_counts[n - 1] for n in (2, 4, 6, 8)))
    print("PASS  every statement holds and every twin fails as it should." if not bad else "FAIL  see BROKEN above.")
    return 1 if bad else 0


if __name__ == "__main__":
    if sys.argv[1:] == ["selftest"]:
        sys.exit(selftest())
    show()
