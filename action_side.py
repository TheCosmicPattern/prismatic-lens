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

import argparse
import sys
from itertools import combinations, permutations, product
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


def recover_steps(count, selections, bases):
    """All nonzero residue types present at least twice, labelled by occurrence.

    Supply EVERY whole selection of two or three distinct indices in range(count).
    Recover the types as sets of indices and the simultaneous moves on them.
    The empty type denotes residue zero. Missing evidence is not a negative.
    This decoder checks the complete-table hypothesis by reconstruction.
    """
    if type(count) is not int or count < 2:
        raise ValueError("need at least two occurrences")
    seen = set()
    partners = [set() for _ in range(count)]
    for selection in selections:
        row = tuple(selection)
        if (len(row) not in (2, 3) or any(type(i) is not int or not 0 <= i < count for i in row)
                or len(set(row)) != len(row)):
            raise ValueError("expected two or three distinct occurrence indices")
        seen.add(frozenset(row))
        if len(row) == 2:
            i, j = row
            partners[i].add(j)
            partners[j].add(i)

    # Complementary types form a complete bipartite component. The
    # self-complementary type forms a clique, including the two-copy case.
    zero = frozenset()
    negative = {zero: zero}
    by_index = {}
    for i, adjacent in enumerate(partners):
        if i in by_index:
            continue
        if not adjacent:
            raise ValueError("isolated occurrence")
        other = frozenset(adjacent)
        own = frozenset(partners[next(iter(other))])
        if len(other) == 1 or own & other:
            own = other = other | {i}
        for group, opposite in ((own, other), (other, own)):
            if len(group) < 2 or any(partners[j] != opposite - {j} for j in group):
                raise ValueError("incomplete complement component")
            negative[group] = opposite
            for j in group:
                by_index[j] = group

    sums = {}
    for row in seen:
        if len(row) == 3:
            for i, j, k in permutations(row):
                key = by_index[i], by_index[j]
                value = negative[by_index[k]]
                if sums.setdefault(key, value) != value:
                    raise ValueError("conflicting completions")
    for x in negative:
        for y in negative:
            if not x or not y:
                sums[x,y] = x or y
            elif y == negative[x]:
                sums[x,y] = zero
            elif (x,y) not in sums:
                if x != y or len(x) != 2:
                    raise ValueError("missing completion")
                # Only x+x+x could require a third copy.
                sums[x,y] = negative[x]

    # A full cycle under addition by one element witnesses a cyclic
    # labelling. Check every sum and every original occurrence against it.
    modulus = len(negative)
    for step in negative:
        order = [zero]
        for _ in range(1, modulus):
            order.append(sums[order[-1],step])
        if len(set(order)) == modulus:
            break
    else:
        raise ValueError("no cyclic labelling")
    if any(sums[x,y] != order[(i+j) % modulus]
           for i,x in enumerate(order) for j,y in enumerate(order)):
        raise ValueError("inconsistent addition")
    for size in (2,3):
        for row in combinations(range(count),size):
            total = zero
            for i in row:
                total = sums[total,by_index[i]]
            if (not total) != (frozenset(row) in seen):
                raise ValueError("inconsistent occurrence selection")
    moves = []
    for base in bases:
        if type(base) is not int or base < 2:
            raise ValueError("integer base at least two required")
        moves.append({x: order[(base*i) % modulus] for i,x in enumerate(order)})
    return moves


def rotate_complement_step(word: int, width: int) -> int:
    """On `width`-bit words: rotate one place, then complement every bit.

    Zero and the all-ones word exchange. They represent the same residue
    modulo 2**width-1 but remain distinct words. At width 3 on 1..6, rotation doubles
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
    cycles, r = divmod(total, denom)
    if r:
        raise ArithmeticError(f"Burnside count {total} leaves remainder {r} on division by {denom}")
    return cycles


def s8_realization() -> dict:
    """Realize the 15 words, 15 readers, 105 contacts, 120 sections, and 28
    alternating forms inside the S_8 action on the 30 extended [8,4,4] binary
    Hamming codes on 8 positions.

    Under A_8, the 30 codes split into two orbits of 15 (side A = words,
    side B = readers), intersecting opposite-side codes in 8 codewords (105
    contacts) or 2 codewords (120 sections). Every permutation sigma in S_8
    induces a matrix P(sigma) in GL(4,2) (each of the 20,160 matrices once
    for an even permutation and once for an odd permutation), obeying the
    inverse-seat law:
      - even sigma: P(sigma^-1) = P(sigma)^-1
      - odd  sigma: P(sigma^-1) = P(sigma)^T
    The 28 single transpositions of S_8 map bijectively onto the 28
    non-degenerate alternating forms (lenses) on F_2^4."""
    rows = [
        0b11111111,
        sum(1 << s for s in range(8) if (s >> 0) & 1),
        sum(1 << s for s in range(8) if (s >> 1) & 1),
        sum(1 << s for s in range(8) if (s >> 2) & 1),
    ]
    c0 = frozenset(
        (rows[0] if (m & 1) else 0) ^ (rows[1] if (m & 2) else 0)
        ^ (rows[2] if (m & 4) else 0) ^ (rows[3] if (m & 8) else 0)
        for m in range(16)
    )

    def apply_perm(perm: tuple[int, ...], code: frozenset[int]) -> frozenset[int]:
        out = []
        for cw in code:
            ncw = 0
            for i in range(8):
                if (cw >> i) & 1:
                    ncw |= 1 << perm[i]
            out.append(ncw)
        return frozenset(out)

    side_map: dict[frozenset[int], int] = {c0: 0}
    stack = [c0]
    for_gens = ((1, 0, 2, 3, 4, 5, 6, 7), (1, 2, 3, 4, 5, 6, 7, 0))
    while stack:
        cur = stack.pop()
        cs = side_map[cur]
        for g in for_gens:
            nxt = apply_perm(g, cur)
            if nxt not in side_map:
                side_map[nxt] = cs ^ 1
                stack.append(nxt)

    side_a = sorted((c for c, s in side_map.items() if s == 0), key=sorted)
    side_b = sorted((c for c, s in side_map.items() if s == 1), key=sorted)

    # All charts give the same count at four visible positions. Keep
    # *which* positions they constrain. Their shared planes identify
    # pairs even after the two charts have lost their names.
    def matching(overlap):
        classes = {}
        for i in range(8):
            signature = frozenset(w for w in overlap if w >> i & 1)
            classes[signature] = classes.get(signature, 0) | (1 << i)
        pairs = frozenset(classes.values())
        if (any(bin(p).count("1") != 2 for p in pairs)
                or {p | q for p, q in combinations(pairs, 2)} != overlap - {0, 255}):
            raise ArithmeticError("shared planes do not recover their pairs")
        return pairs

    contacts = [a & b for a in side_a for b in side_b if len(a & b) == 8]
    matchings = {matching(common) for common in contacts}
    same_side = {len(a & b) for side in (side_a, side_b) for a, b in combinations(side, 2)}

    # Lines of PG(3,2) on side A: triples sharing a 4-codeword intersection
    line_map: dict[frozenset[int], set[int]] = {}
    for i, a1 in enumerate(side_a):
        for j in range(i + 1, 15):
            line_map.setdefault(a1 & side_a[j], set()).update((i, j))
    third: dict[tuple[int, int], int] = {}
    for pts in line_map.values():
        a, b, c = sorted(pts)
        third[(a, b)] = third[(b, a)] = c
        third[(a, c)] = third[(c, a)] = b
        third[(b, c)] = third[(c, b)] = a

    vec_to_a: dict[int, int] = {}
    a_to_vec: dict[int, int] = {}

    def assign(vec: int, idx: int) -> None:
        vec_to_a[vec] = idx
        a_to_vec[idx] = vec

    assign(1, 0)
    assign(2, 1)
    assign(3, third[(0, 1)])
    e3 = next(i for i in range(15) if i not in a_to_vec)
    assign(4, e3)
    for v in (1, 2, 3):
        assign(4 ^ v, third[(e3, vec_to_a[v])])
    e4 = next(i for i in range(15) if i not in a_to_vec)
    assign(8, e4)
    for v in range(1, 8):
        assign(8 ^ v, third[(e4, vec_to_a[v])])

    b_to_reader: dict[int, int] = {}
    for bi, bcode in enumerate(side_b):
        zeros = {a_to_vec[ai] for ai, acode in enumerate(side_a) if len(acode & bcode) == 8}
        b_to_reader[bi] = next(r for r in WORDS if {w for w in WORDS if reads(r, w) == 0} == zeros)

    a_idx = {c: a_to_vec[i] for i, c in enumerate(side_a)}
    b_idx = {c: b_to_reader[i] for i, c in enumerate(side_b)}
    basis_codes = [side_a[vec_to_a[1 << bit]] for bit in range(4)]

    def mat_mul_vec(cols: tuple[int, ...], v: int) -> int:
        out = 0
        for bit in range(4):
            if (v >> bit) & 1:
                out ^= cols[bit]
        return out

    def mat_transpose(cols: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(
            sum(((cols[j] >> i) & 1) << j for j in range(4))
            for i in range(4)
        )

    def mat_mul(m1: tuple[int, ...], m2: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(mat_mul_vec(m1, m2[j]) for j in range(4))

    def mat_inv(cols: tuple[int, ...]) -> tuple[int, ...]:
        back = {mat_mul_vec(cols, v): v for v in range(16)}
        return tuple(back[1 << bit] for bit in range(4))

    perm_to_mat: dict[tuple[int, ...], tuple[bool, tuple[int, ...]]] = {}
    even_mats: set[tuple[int, ...]] = set()
    odd_mats: set[tuple[int, ...]] = set()
    for perm in permutations(range(8)):
        m0, m1, m2, m3, m4, m5, m6, m7 = (1 << p for p in perm)
        lo = [((x & 1) * m0) | (((x >> 1) & 1) * m1) | (((x >> 2) & 1) * m2) | (((x >> 3) & 1) * m3) for x in range(16)]
        hi = [((x & 1) * m4) | (((x >> 1) & 1) * m5) | (((x >> 2) & 1) * m6) | (((x >> 3) & 1) * m7) for x in range(16)]
        c0_img = frozenset(lo[cw & 15] | hi[cw >> 4] for cw in basis_codes[0])
        if c0_img in a_idx:
            cols = (
                a_idx[c0_img],
                a_idx[frozenset(lo[cw & 15] | hi[cw >> 4] for cw in basis_codes[1])],
                a_idx[frozenset(lo[cw & 15] | hi[cw >> 4] for cw in basis_codes[2])],
                a_idx[frozenset(lo[cw & 15] | hi[cw >> 4] for cw in basis_codes[3])],
            )
            even_mats.add(cols)
            perm_to_mat[perm] = (False, cols)
        else:
            cols = (
                b_idx[c0_img],
                b_idx[frozenset(lo[cw & 15] | hi[cw >> 4] for cw in basis_codes[1])],
                b_idx[frozenset(lo[cw & 15] | hi[cw >> 4] for cw in basis_codes[2])],
                b_idx[frozenset(lo[cw & 15] | hi[cw >> 4] for cw in basis_codes[3])],
            )
            odd_mats.add(cols)
            perm_to_mat[perm] = (True, cols)

    even_inv_ok = odd_t_ok = odd_inv_ok = 0
    for perm, (odd, cols) in perm_to_mat.items():
        inv_p = [0] * 8
        for i, j in enumerate(perm):
            inv_p[j] = i
        _, inv_cols = perm_to_mat[tuple(inv_p)]
        if not odd:
            if inv_cols == mat_inv(cols):
                even_inv_ok += 1
        else:
            if inv_cols == mat_transpose(cols):
                odd_t_ok += 1
            if inv_cols == mat_inv(cols):
                odd_inv_ok += 1

    alt_set = set()
    for co in LENSES:
        cols = [0, 0, 0, 0]
        for c, (i, j) in zip(co, PAIRS):
            if c:
                cols[i] |= 1 << j
                cols[j] |= 1 << i
        alt_set.add(tuple(cols))

    transp_mats: set[tuple[int, ...]] = set()
    for i, j in combinations(range(8), 2):
        p = list(range(8))
        p[i], p[j] = p[j], p[i]
        odd, cols = perm_to_mat[tuple(p)]
        if not odd:
            raise ArithmeticError(f"transposition {(i, j)} recorded as an even permutation")
        transp_mats.add(cols)

    involutory_lenses = sum(1 for cols in alt_set if mat_mul(cols, cols) == (1, 2, 4, 8))
    return {
        "codes": len(side_map),
        "side_a": len(side_a),
        "side_b": len(side_b),
        "contacts": len(contacts),
        "matchings": len(matchings),
        "same_side": sorted(same_side),
        "sections": sum(1 for a in side_a for b in side_b if len(a & b) == 2),
        "lines": len(line_map),
        "lines_xor_zero": all((a_to_vec[a] ^ a_to_vec[b] ^ a_to_vec[c]) == 0 for a, b, c in map(sorted, line_map.values())),
        "even_mats": len(even_mats),
        "odd_mats": len(odd_mats),
        "even_inv_ok": even_inv_ok,
        "odd_t_ok": odd_t_ok,
        "odd_inv_ok": odd_inv_ok,
        "transpositions_equal_lenses": transp_mats == alt_set and len(transp_mats) == 28,
        "involutory_lenses": involutory_lenses,
    }


def fano_remainder_action() -> dict:
    """Action of the base-10 remainder map x -> 3x (mod 7), fixing 7, on all 30
    Fano planes (Steiner triple systems STS(7)) on {1..7}.

    The 30 Fano planes decompose into three 2-cycles and four 6-cycles.
    Exactly two Fano planes are shift-invariant modulo 7 (the difference sets
    {1, 2, 4} and {3, 5, 6}); the remainder map swaps them, while doubling
    (x -> 2x mod 7) fixes both. Their 7x7 cross-incidence matrix B = A_+ A_-^T
    satisfies B B^T = B^T B = 4I + 11J."""
    base = frozenset(
        frozenset((a, b, a ^ b))
        for a in range(1, 8) for b in range(a + 1, 8)
        if (a ^ b) > b
    )

    def act(pmap: dict[int, int], fano: frozenset[frozenset[int]]) -> frozenset[frozenset[int]]:
        return frozenset(frozenset(pmap[x] for x in line) for line in fano)

    all_fanos = {act({i + 1: p[i] for i in range(7)}, base) for p in permutations(range(1, 8))}
    t_map = {**remainder_move(10, 7), 7: 7}
    dbl_map = {x: (2 * x) % 7 for x in range(1, 7)}
    dbl_map[7] = 7
    shift = {1: 2, 2: 3, 3: 4, 4: 5, 5: 6, 6: 7, 7: 1}

    orbits_t = cycle_lengths({f: act(t_map, f) for f in all_fanos})
    cyclic = [f for f in all_fanos if act(shift, f) == f]
    t_swaps_cyclic = len(cyclic) == 2 and act(t_map, cyclic[0]) == cyclic[1] and act(t_map, cyclic[1]) == cyclic[0]
    dbl_fixes_cyclic = all(act(dbl_map, f) == f for f in cyclic)

    lp = [{((k + d - 1) % 7) + 1 for d in (1, 2, 4)} for k in range(7)]
    lm = [{((k + d - 1) % 7) + 1 for d in (3, 5, 6)} for k in range(7)]
    matrix_planes = {frozenset(map(frozenset, lines)) for lines in (lp, lm)}
    cross = [[len(lp[i] & lm[j]) for j in range(7)] for i in range(7)]
    cross_sq = [[sum(cross[i][k] * cross[j][k] for k in range(7)) for j in range(7)] for i in range(7)]
    cross_t_sq = [[sum(cross[k][i] * cross[k][j] for k in range(7)) for j in range(7)] for i in range(7)]
    same_sq = [[len(lp[i] & lp[j]) for j in range(7)] for i in range(7)]
    return {
        "count": len(all_fanos),
        "orbits": orbits_t,
        "signature": signature(orbits_t, 6),
        "cyclic_count": len(cyclic),
        "t_swaps_cyclic": t_swaps_cyclic,
        "dbl_fixes_cyclic": dbl_fixes_cyclic,
        "cross_bbt": cross_sq,
        "cross_btb": cross_t_sq,
        "matrix_uses_cyclic_planes": matrix_planes == set(cyclic),
        "same_aat": same_sq,
    }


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
    expect("the two words representing zero exchange, while their common residue stays zero",
           all(rotate_complement_step(0, w) == (1 << w)-1 and
               rotate_complement_step((1 << w)-1, w) == 0 for w in range(1,13)))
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
    # S_8 realization on the 30 extended [8,4,4] binary Hamming codes
    s8 = s8_realization()
    expect("the 30 extended [8,4,4] Hamming codes split under A_8 into 15 words and 15 readers, with 105 contacts "
           "(intersection 8), 120 sections (intersection 2), and 35 PG(3,2) lines XORing to zero",
           (s8["codes"], s8["side_a"], s8["side_b"]) == (30, 15, 15)
           and (s8["contacts"], s8["sections"], s8["lines"]) == (105, 120, 35)
           and s8["lines_xor_zero"])
    expect("six shared planes recover a different perfect matching at every contact, "
           "while distinct charts on one side share just two planes",
           s8["matchings"] == s8["contacts"] == 7 * 5 * 3 and s8["same_side"] == [4])
    expect("every one of the 40,320 permutations of S_8 induces a matrix in GL(4,2) (20,160 even and 20,160 odd), "
           "obeying the inverse-seat law: P(s^-1) = P(s)^-1 for even s, and P(s^-1) = P(s)^T for odd s",
           (s8["even_mats"], s8["odd_mats"]) == (20160, 20160)
           and s8["even_inv_ok"] == 20160 and s8["odd_t_ok"] == 20160)
    expect("twin: P(s^-1) = P(s)^-1 fails on odd permutations, holding only on the 48 orthogonal matrices of O(4,2)",
           s8["odd_inv_ok"] == 48)
    expect("the 28 single transpositions of S_8 map bijectively onto the 28 non-degenerate alternating forms (lenses), "
           "of which 4 are involutory (B^2 = I)",
           s8["transpositions_equal_lenses"] and s8["involutory_lenses"] == 4)
    # Action of x -> 3x (mod 7) on all 30 Fano planes on {1..7}
    fano = fano_remainder_action()
    expect("under x -> 3x (mod 7) fixing 7, the 30 Fano planes split into three 2-cycles and four 6-cycles "
           "(signature 7 : 7 : 8 : 8), swapping the unique pair of shift-invariant cyclic Fano planes",
           fano["count"] == 30 and fano["orbits"] == [2, 2, 2, 6, 6, 6, 6]
           and tuple(fano["signature"][d] for d in (1, 2, 3, 6)) == (7, 7, 8, 8)
           and fano["cyclic_count"] == 2 and fano["t_swaps_cyclic"])
    expect("twin: doubling (x -> 2x mod 7, order 3) fixes both cyclic Fano planes instead of swapping them",
           fano["dbl_fixes_cyclic"])
    expect("the two line families used for the matrix are exactly the two shift-invariant planes on these labels",
           fano["matrix_uses_cyclic_planes"])
    expect("the 7x7 cross-incidence matrix B = A_+ A_-^T of the cyclic Fano pair obeys B B^T = B^T B = 4I + 11J "
           "(diagonal 15, off-diagonal 11), while same-side A_+ A_+^T = 2I + J (diagonal 3, off-diagonal 1)",
           fano["cross_bbt"] == fano["cross_btb"]
           and all(fano["cross_bbt"][i][j] == (15 if i == j else 11) for i in range(7) for j in range(7))
           and all(fano["same_aat"][i][j] == (3 if i == j else 1) for i in range(7) for j in range(7)))
    print("PASS  every statement holds and every twin fails as it should." if not bad else "FAIL  see BROKEN above.")
    return 1 if bad else 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Display the action table or run its checks.")
    parser.add_argument("command", nargs="?", choices=["selftest"], help="run the verification suite")
    if parser.parse_args().command == "selftest":
        sys.exit(selftest())
    show()
