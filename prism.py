#!/usr/bin/env python3
"""prism -- split a repeating expansion two ways at once, and ask whether the
integer sequences that come out of it are already catalogued.

Take a base b and a modulus n with no common factor. The expansion of 1/n in
base b repeats. In exact integers this program gives:

  the number side   b^period - 1 split into its cyclotomic factors, one for
                    each divisor d of the period
  the digit side    one integer channel for each of the same divisors, laid
                    over the digits (or the remainders) at every position
  the two together  which factors are written in the digits (a silent
                    channel) and which arrive only by carrying
  the scene         period, block, remainders, which digits never occur, how
                    the blocks of each width add up

From declared rules (one rule, one sequence, nothing fitted) it generates
integer sequences and compares each with a copy of the OEIS that you supply.

    python3 prism.py scene 10 7
    python3 prism.py discrepancy 2 18 [--unsigned] [--quiet 0 1 2]
    python3 prism.py rules
    python3 prism.py scan --oeis stripped.gz [--names names.gz] [--entries DIR] [--fetch CACHE]
    python3 prism.py diverge RULE_A RULE_B --base B
    python3 prism.py residual RULE_A RULE_B --base B [--oeis stripped.gz]
    python3 prism.py index --oeis stripped.gz --out INDEX_FILE
    python3 prism.py where --oeis stripped.gz [--index INDEX_FILE]
    python3 prism.py selftest

Standard library only. No OEIS data is in this repository and none may be
added: it is governed by the OEIS End-User License. Download stripped.gz and
names.gz from oeis.org yourself and pass their paths. `--fetch` asks oeis.org
for a candidate's long term list when the local evidence runs out. A later
scan reuses the downloaded terms from the cache directory you name.

WHAT "ABSENT" MEANS. That in the copy searched no catalogued sequence was
found to be this one. It does not mean the sequence is new. The copy has a
date; a sequence can be present under a transformation this search does not
try; and an absent sequence may simply be of no interest. See README.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import mmap
import os
import re
import struct
import sys
import zlib
from itertools import product
from math import gcd, lcm, prod

# --------------------------------------------------------------------------- #
# exact arithmetic
# --------------------------------------------------------------------------- #

def factor(n: int) -> dict[int, int]:
    """Prime factorization by trial division. Exact; slow for large primes."""
    out: dict[int, int] = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


_WITNESSES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
_PROVEN_BELOW = 3_317_044_064_679_887_385_961_981


def is_prime(n: int) -> bool:
    """Miller-Rabin with the first thirteen primes as witnesses. That is a
    proof of primality for n below 3.3 * 10^24 and a strong test above it."""
    if n < 2:
        return False
    for q in _WITNESSES:
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    for a in _WITNESSES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factor_bounded(n: int, limit: int = 200_000) -> tuple[dict[int, int], int]:
    """(prime factors found, what is left). Divides out every prime up to
    `limit`; what is left is 1, or a prime (then it is added to the factors),
    or a composite with no factor up to `limit`, returned unfactored."""
    out: dict[int, int] = {}
    q = 2
    while q <= limit and q * q <= n:
        while n % q == 0:
            out[q] = out.get(q, 0) + 1
            n //= q
        q += 1 if q == 2 else 2
    if n > 1 and (q * q > n or is_prime(n)):
        out[n] = out.get(n, 0) + 1
        n = 1
    return out, n


def divisors(n: int) -> list[int]:
    ds = [1]
    for p, e in factor(n).items():
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return sorted(ds)


def mobius(n: int) -> int:
    f = factor(n)
    return 0 if any(e > 1 for e in f.values()) else (-1) ** len(f)


def order(b: int, n: int) -> int:
    """Smallest m >= 1 with b^m = 1 (mod n); 0 if b and n share a factor."""
    if n < 2 or gcd(b, n) != 1:
        return 0
    m, pw = 1, b % n
    while pw != 1:
        pw = pw * b % n
        m += 1
    return m


def cyclotomic(d: int, b: int) -> int:
    """Phi_d(b), exactly: the product of (b^e - 1)^mu(d/e) over e dividing d."""
    num = den = 1
    for e in divisors(d):
        mu = mobius(d // e)
        if mu == 1:
            num *= b ** e - 1
        elif mu == -1:
            den *= b ** e - 1
    q, r = divmod(num, den)
    if r:
        raise ArithmeticError(f"Phi_{d}({b}): the product leaves remainder {r} on division by {den}")
    return q


def digits(value: int, base: int, width: int) -> list[int]:
    out = []
    for _ in range(width):
        out.append(value % base)
        value //= base
    return out[::-1]


def discrepancy(b: int, m: int, *, signed=True, quiet=(), active=()) -> dict:
    """Sparsest m-place words divisible by every channel but not their product.

    Positions start at the left with zero. Count words with their positions
    fixed, including all distinct rotations. Return one example on ties.
    """
    if type(b) is not int or type(m) is not int or b < 2 or m < 1:
        raise ValueError("use an integer base >= 2 and a positive width")
    quiet, active = set(quiet), set(active)
    if quiet & active or any(type(j) is not int or not 0 <= j < m for j in quiet | active):
        raise ValueError("use disjoint quiet and active positions inside the word")
    modulus = b**m - 1
    separate = lcm(*(cyclotomic(k, b) for k in divisors(m)))
    scale = modulus // separate

    def keep(table, key, cost, count, word):
        old = table.get(key)
        if old is None or cost < old[0]:
            table[key] = cost, count, word
        elif cost == old[0]:
            table[key] = cost, count + old[1], min(word, old[2])

    # Every scaled carry is a nonzero integer strictly between -J and J.
    # Its residue fixes the next residue but leaves two possible lifts.
    best = {}
    for start in range(1-scale if signed else 1, scale):
        if not start:
            continue
        paths = {start: (0, 1, ())}
        for j in range(m):
            following = {}
            for carry, (cost, count, prefix) in paths.items():
                q, r = divmod(b*carry, scale)
                for digit, after in ((q, r), (q+1, r-scale)):
                    if abs(digit) >= b or (not signed and after < 0):
                        continue
                    if (j in quiet and digit) or (j in active and not digit):
                        continue
                    keep(following, after, cost + (digit != 0), count, prefix + (digit,))
            paths = following
            if not paths:
                break
        # Returning to the same residue alone accepts a different seam.
        if start in paths:
            keep(best, None, *paths[start])
    minimum, count, word = best.get(None, (None, 0, None))
    return dict(modulus=modulus, separate=separate, minimum=minimum, count=count, word=word)


# --------------------------------------------------------------------------- #
# the scene of one expansion
# --------------------------------------------------------------------------- #

def _expansion_orbit(b: int, n: int) -> tuple[list[int], list[int]]:
    """Actual remainders and displayed digits of the purely repeating expansion."""
    if b < 2 or n < 2:
        raise ValueError(f"need a base of at least 2 and a modulus of at least 2 (got base {b}, modulus {n})")
    if gcd(b, n) != 1:
        raise ValueError(f"{b} and {n} share a factor: 1/{n} does not purely repeat in base {b}")
    orbit, dg = [], []
    r = 1
    while True:
        orbit.append(r)
        digit, r = divmod(b * r, n)
        dg.append(digit)
        if r == 1:
            return orbit, dg


def carry_preimages(b: int, counts):
    """All nonconstant words producing the given counts in cyclic order."""
    z = tuple(counts)
    if type(b) is not int or b < 2 or not z or any(type(t) is not int or not 0 <= t <= b-2 for t in z):
        raise ValueError("expected a base >= 2 and one count in 0..base-2 per cut")
    choices = [(s, s+1) if s == t else (s + (s > t),) for s, t in zip(z, z[1:]+z[:1])]
    # At equal counts the two digits can vary independently, except
    # for constant words. Those need a convention at exact contact.
    for word in product(*choices):
        if min(word) != max(word):
            yield word


def scene(b: int, n: int) -> dict:
    """Purely repeating 1/n in base b: exact orbit, digit block and integer spectrum."""
    orbit, dg = _expansion_orbit(b, n)
    m = len(orbit)
    whole = b ** m - 1
    rep = whole // n
    spectrum = [(d, cyclotomic(d, b)) for d in divisors(m)]
    # The remainder at a cut supplies the fraction seen there. At
    # period one a constant background can tie, so leave that choice open.
    counts = [(b-1)*r//n for r in orbit] if m > 1 else None
    half = m % 2 == 0 and pow(b, m // 2, n) == n - 1
    return {
        "base": b, "modulus": n, "period": m,
        "repetend": rep, "digits": dg,
        "orbit": orbit, "carry_counts": counts,
        "spectrum": spectrum, "spectrum_product_is_whole": prod(v for _, v in spectrum) == whole,
        "carries_modulus": [d for d, v in spectrum if gcd(v, n) > 1],
        "half_turn_is_complement": half,
        "halves_sum_to_all_top_digits": half and all(dg[i] + dg[i + m // 2] == b - 1 for i in range(m // 2)),
    }


def channel_coefficients(d: int, m: int) -> list[int]:
    """The integer coefficients of prism channel d for a return of length m:
    c_d(k) for k = 0 .. m-1, where c_d(k) is the sum of e * mu(d/e) over the
    common divisors e of d and k. For m = 6 these are the four rows
    (1,1,1,1,1,1), (1,-1,1,-1,1,-1), (2,-1,-1,2,-1,-1), (2,1,-1,-2,-1,1)."""
    return [sum(e * mobius(d // e) for e in divisors(gcd(d, k) or d)) for k in range(m)]


def _fold(values: list[int], e: int) -> list[int]:
    sums = [0] * e
    for j, value in enumerate(values):
        sums[j % e] += value
    return sums


def _channel_periods(values: list[int]) -> dict[int, list[int]]:
    """C_d(o) = sum_{e|d} e*mu(d/e)*F_e(o mod e), F_e the attained phase sums."""
    m = len(values)
    if not m:
        raise ValueError("a period must contain at least one occurrence")
    folds = {e: _fold(values, e) for e in divisors(m)}
    out = {}
    for d in folds:
        terms = [(e, e * mobius(d // e), folds[e]) for e in divisors(d)]
        out[d] = [sum(weight * row[o % e] for e, weight, row in terms if weight)
                  for o in range(d)]
    return out


def prism(values: list[int]) -> dict[int, list[int]]:
    """Exact integer channels at every origin of one nonempty period.
    Their sum is m times the original reading; they mutually annihilate.
    Channel d has period dividing d, so compute it once on those d origins."""
    m = len(values)
    return {d: row * (m // d) for d, row in _channel_periods(values).items()}


def totient(d: int) -> int:
    out = d
    for p in factor(d):
        out -= out // p
    return out


def silent(values: list[int], d: int) -> bool:
    """Whether channel d of one period of values is zero at every origin.

    Channel d is zero everywhere exactly when the polynomial with these
    coefficients is divisible by the cyclotomic polynomial Phi_d(x). That is
    tested without building Phi_d: fold the period onto d positions, then for
    each prime p dividing d subtract the copy shifted by d/p. What is left is
    zero exactly when Phi_d divides. Cost: the period, plus d per prime."""
    s = _fold(values, d)
    for p in factor(d):
        step = d // p
        s = [s[(j - step) % d] - s[j] for j in range(d)]
    return not any(s)


def forced_silences(labels) -> list[int]:
    """Channels silent under every real weighting of these hashable labels.

    Equal labels get the same weight. Use tuples to make a neighbouring
    digit available, keeping the original cyclic positions.
    """
    labels = tuple(labels)
    if not labels:
        raise ValueError("a period must contain at least one occurrence")
    remaining = divisors(len(labels))
    for label in set(labels):
        indicator = [int(x == label) for x in labels]
        remaining = [d for d in remaining if silent(indicator, d)]
        if not remaining:
            break
    return remaining


def cyclotomic_polynomial(d: int) -> list[int]:
    """Coefficients of Phi_d(x), highest power first."""
    num = [1] + [0] * (d - 1) + [-1]                       # x^d - 1
    for e in divisors(d)[:-1]:
        num, rem = poly_divmod(num, cyclotomic_polynomial(e))
        if any(rem):
            raise ArithmeticError(f"Phi_{e}(x) leaves remainder {rem} in x^{d} - 1")
    return num


def poly_divmod(a: list[int], b: list[int]) -> tuple[list[int], list[int]]:
    """Exact division of integer polynomials (highest power first) by a monic b."""
    a, q = a[:], []
    while len(a) >= len(b):
        c = a[0]
        q.append(c)
        for i, v in enumerate(b):
            a[i] -= c * v
        a.pop(0)
    return q or [0], a


def written_in_digits(dg: list[int], d: int) -> list[int] | None:
    """If Phi_d(x) divides the polynomial whose coefficients are the digits,
    the other factor (highest power first); otherwise None. When it divides,
    setting x = base shows Phi_d(base) dividing the block with no carrying:
    142857 = (x^2 + x + 1)(x^3 + 3x^2 - 2x + 7) at x = 10."""
    q, rem = poly_divmod(dg, cyclotomic_polynomial(d))
    return None if any(rem) else q


def harmonics(b: int, n: int) -> list[dict]:
    """The two sides of 1/n in base b laid next to each other, one row per
    divisor d of the period.

      number side   Phi_d(b), its common factors with n, and whether the
                    entire value still divides the block after division by n
      digit side    channel d of the digits at the first position, and whether
                    the channel is silent (zero at every position)

    A silent channel d > 1 means Phi_d(x) divides the digit polynomial, so
    Phi_d(b) divides the block and is written in the digits without carrying.
    A sounding channel means that factor, if the block has it, arrives only
    through carrying."""
    return _harmonics(scene(b, n))


def _harmonics(s: dict) -> list[dict]:
    periods = _channel_periods(s["digits"])
    rows = []
    for d, value in s["spectrum"]:
        rows.append({"d": d, "phi": value, "holds_modulus": gcd(value, s["modulus"]) > 1,
                     "divides_block": s["repetend"] % value == 0,
                     "channel": periods[d][0],
                     "silent": not any(periods[d])})
    return rows


def cycle_lengths(move: dict) -> list[int]:
    """Lengths of the cycles of a permutation given as {item: where it goes}."""
    if set(move.values()) != set(move):
        raise ValueError("cycle lengths require a permutation of the supplied items")
    seen, out = set(), []
    for x in move:
        length = 0
        while x not in seen:
            seen.add(x)
            x = move[x]
            length += 1
        if length:
            out.append(length)
    return sorted(out)


def signature(lengths: list[int], m: int) -> dict[int, int]:
    """How much of a permutation each prism channel holds: for each divisor d
    of the return length m, the rank of channel d on the items permuted. A
    cycle of length L carries channel d exactly when d divides L, and then
    carries totient(d) of it; so the rank is totient(d) times the number of
    cycles whose length d divides. The ranks sum to the number of items."""
    if m < 1 or any(L < 1 or m % L for L in lengths):
        raise ValueError("the declared return must be a positive multiple of every cycle length")
    return {d: totient(d) * sum(1 for L in lengths if L % d == 0) for d in divisors(m)}


def separation_profile(b: int, n: int) -> dict:
    """How ties between positions of one period of 1/n in base b resolve as
    consecutive-digit window width grows from 1 to the separation width.

    At each width w, each position i is read by its cyclic w-digit window.
    `ties_by_width[w - 1]` counts ordered pairs of distinct positions still
    sharing the same w-digit window (`U_w`), and `excluded_by_width[w - 1]`
    counts ordered pairs already told apart (`E_w = m(m - 1) - U_w`), so
    U_w + E_w = m(m - 1) and every newly separated pair transfers one-for-one
    from U to E (`Delta E = -Delta U`). `total_ties` is the sum of U_w across
    all widths until U_w = 0."""
    orbit, _ = _expansion_orbit(b, n)
    return _separation_profile(b, n, orbit)


def _separation_profile(b: int, n: int, orbit: list[int]) -> dict:
    m = len(orbit)
    total_pairs = m * (m - 1)
    ties_by_width: list[int] = []
    excluded_by_width: list[int] = []
    distinct_by_width: list[int] = []
    scale = 1
    while True:
        scale *= b
        counts: dict[int, int] = {}
        for r in orbit:
            key = scale * r // n
            counts[key] = counts.get(key, 0) + 1
        u = sum(c * (c - 1) for c in counts.values())
        ties_by_width.append(u)
        excluded_by_width.append(total_pairs - u)
        distinct_by_width.append(len(counts))
        if u == 0:
            break
    resolved_by_step = [ties_by_width[i] - ties_by_width[i + 1] for i in range(len(ties_by_width) - 1)]
    return {
        "separation": len(ties_by_width),
        "ties_by_width": ties_by_width,
        "excluded_by_width": excluded_by_width,
        "distinct_by_width": distinct_by_width,
        "resolved_by_step": resolved_by_step,
        "total_ties": sum(ties_by_width),
        "conservation_holds": all(u + e == total_pairs for u, e in zip(ties_by_width, excluded_by_width)),
    }


def alignments(b: int, n: int) -> dict:
    """One period of 1/n in base b, read as a scene.

    The occurrences are the positions of one period. Three views of each
    position are taken together: its digit, the remainder it is read from,
    and where it falls in the period. From those:

      tableau     how often each digit occurs
      excluded    the digits that never occur
      ties        ordered pairs of distinct positions showing the same digit
      separation  the least positive window width that distinguishes the
                  positions (read cyclically); a one-position period returns 1
      blocks      for each proper divisor t of the period, the sum of the
                  blocks of t digits, and the multiple of b^t - 1 it is, or
                  None when it is not a multiple. b^t - 1 is the block of t
                  top digits: the value that stands where zero would after a
                  complement.
      steps       each long-division step b * r = digit * n + next r: what
                  is seen, what it accounts for, and what is carried
    """
    return _alignments(scene(b, n))


def _alignments(s: dict) -> dict:
    b, n = s["base"], s["modulus"]
    m, dg, orb = s["period"], s["digits"], s["orbit"]
    tableau: dict[int, int] = {}
    for d in dg:
        tableau[d] = tableau.get(d, 0) + 1
    profile = _separation_profile(b, n, orb)
    blocks = []
    for width in divisors(m)[:-1]:
        total = 0
        for start in range(0, m, width):
            value = 0
            for d in dg[start:start + width]:
                value = value * b + d
            total += value
        top = b ** width - 1
        blocks.append((width, total, total // top if total % top == 0 else None))
    return {
        "tableau": dict(sorted(tableau.items())),
        "excluded": [d for d in range(b) if d not in tableau],
        "ties": profile["ties_by_width"][0],
        "separation": profile["separation"],
        "blocks": blocks,
        "steps": [(orb[i], dg[i], orb[(i + 1) % m]) for i in range(m)],
        "steps_recompose": all(b * orb[i] == dg[i] * n + orb[(i + 1) % m] for i in range(m)),
    }


def show_scene(s: dict) -> str:
    b, n, m = s["base"], s["modulus"], s["period"]
    L = [f"1/{n} in base {b}",
         f"  period      {m}   (the order of {b} modulo {n})",
         f"  repetend    {s['repetend']}   digits {' '.join(map(str, s['digits']))}",
         f"  orbit       {' '.join(map(str, s['orbit']))}   (remainders the digits are read from)"]
    if s["carry_counts"] is None:
        L.append("  carries     constant word: choose a display at exact contact")
    else:
        trial = f"uniform additions 1 to {b-2}" if b > 2 else "no interior additions"
        L.append("  carries     " + " ".join(map(str, s["carry_counts"])) + f"   (counts by cut, {trial})")
    L.append(f"  spectrum    {b}^{m} - 1 = " + " * ".join(f"Phi_{d}" for d, _ in s["spectrum"]))
    for d, v in s["spectrum"]:
        fs, left = factor_bounded(v)
        f = " * ".join(f"{p}^{e}" if e > 1 else str(p) for p, e in sorted(fs.items())) or "1"
        if left > 1:
            f = (f + " * " if fs else "") + f"[{left}: composite, no factor below 200000]"
        elif any(q >= _PROVEN_BELOW for q in fs):
            f += "   (largest factor passed a strong test, not a proof)"
        common = gcd(v, n)
        mark = f"   (gcd with {n} = {common})" if common > 1 else ""
        L.append(f"              Phi_{d}({b}) = {v} = {f}{mark}")
    L.append(f"              product equals {b}^{m} - 1: {s['spectrum_product_is_whole']}")
    if s["half_turn_is_complement"]:
        L.append(f"  complement  {b}^{m // 2} = -1 (mod {n}): the second half of the block is the "
                 f"complement of the first; each pair of digits sums to {b - 1}: {s['halves_sum_to_all_top_digits']}")
    elif n == 2:
        L.append("  complement  -1 equals 1 modulo 2. The one-digit period has no two halves.")
    else:
        L.append(f"  complement  -1 is not a power of {b} modulo {n}: the block has no complementary halves")
    a = _alignments(s)
    L.append("  tableau     " + "  ".join(f"{d}x{c}" for d, c in a["tableau"].items())
             + f"   (digit x times seen; {a['ties']} ordered pairs of positions share a digit)")
    L.append("  excluded    " + (" ".join(map(str, a["excluded"])) if a["excluded"] else "none")
             + "   (digits that never occur)")
    L.append(f"  separation  {a['separation']} consecutive digit(s) tell every position apart")
    for width, total, k in a["blocks"]:
        L.append(f"  blocks      of {width}: sum {total} = "
                 + (f"{k} x {b ** width - 1}" if k is not None
                    else f"not a multiple of {b ** width - 1}: these blocks do not align"))
    L.append(f"  steps       {b} x remainder = digit x {n} + next remainder, at every position: {a['steps_recompose']}")
    if m <= 400:
        for d, vals in prism(s["digits"]).items():
            shown = " ".join(map(str, vals)) if len(vals) <= 12 else " ".join(map(str, vals[:12])) + " ..."
            note = "   (silent)" if not any(vals) else ""
            L.append(f"  prism       channel {d}: {shown}{note}")
        L.append(f"              the channels sum, at each position, to {s['period']} x its digit")
    L.append("  two sides   divisor | number side: Phi_d(base) | digit side: channel d at the first position")
    for h in _harmonics(s):
        d = h["d"]
        if h["silent"] and d > 1:
            q = written_in_digits(s["digits"], d) if m <= 60 else None
            side = "silent: Phi_%d(x) divides the digits as a polynomial" % d
            if q is not None:
                side += ", other factor " + _show_poly(q)
        elif h["channel"] == 0 and not h["silent"]:
            side = "0 at the first position, nonzero elsewhere in the period"
        else:
            side = f"sounds, {h['channel']}"
            if d == 1:
                side += "  (the digit sum)"
        num = _short(h["phi"])
        if not h["divides_block"]:
            common = gcd(h["phi"], s["repetend"])
            num += f"  (gcd with block = {_short(common)})"
        L.append(f"              {d:>4} | {num} | {side}")
    return "\n".join(L)


def _short(value: int) -> str:
    """A number as written, or its first and last twelve digits when it has more than forty."""
    s = str(value)
    return s if len(s) <= 40 else f"{s[:12]}...{s[-12:]} ({len(s)} digits)"


def _show_poly(c: list[int]) -> str:
    out, deg = [], len(c) - 1
    for i, v in enumerate(c):
        if v == 0:
            continue
        p = deg - i
        mag = "" if abs(v) == 1 and p else str(abs(v))
        term = mag + ("x" if p else "") + (f"^{p}" if p > 1 else "")
        out.append(("- " if v < 0 else "+ " if out else "") + term)
    return " ".join(out) or "0"


# --------------------------------------------------------------------------- #
# sequences, each from one declared rule
# --------------------------------------------------------------------------- #

def _coprime_from(b: int, count: int) -> list[int]:
    out, n = [], 2
    while len(out) < count:
        if gcd(n, b) == 1:
            out.append(n)
        n += 1
    return out


PRIME_CAP = 60_000


def _take(b: int, k: int, keep) -> list[int]:
    """The first k primes not dividing b that satisfy `keep`, looking no
    further than PRIME_CAP. Fewer than k means there were no more below it."""
    out, n = [], 2
    while len(out) < k and n < PRIME_CAP:
        if b % n and is_prime(n) and keep(n):
            out.append(n)
        n += 1
    return out


def has_fourth_root(b: int, q: int) -> bool:
    """Whether x^4 = b has a solution modulo the prime q, q not dividing b.
    The units modulo q are cyclic, so b is a fourth power exactly when
    b^((q-1)/gcd(4, q-1)) is 1."""
    return pow(b, (q - 1) // gcd(4, q - 1), q) == 1


def track_scene(x: int, b: int, y: int = 1) -> dict:
    """Exact fate of every positive additive reduction trajectory (any base).
    A cyclic report separates its actual prefix and cycle. An escaping report
    supplies the first certified state of its indefinitely additive continuation.
    See NOTE_reduction_tracks.md for termination of this decision procedure.
    """
    if b < 2 or x < 1 or y < 1:
        raise ValueError("Require base >= 2 and positive increment and start")
    g, seen, history = gcd(b, x), {}, []
    while y not in seen:
        if y % g:
            return {"prefix": history, "cycle": [], "escape": y}
        seen[y] = len(history)
        history.append(y)
        y += x
        while y % b == 0:
            y //= b
    i = seen[y]
    return {"prefix": history[:i], "cycle": history[i:], "escape": None}


def cyclic_track_states(x: int, b: int) -> set[int]:
    """All cyclic states, computed from actual residue orbits of the
    coprime increment and the shared-factor admissibility of every cycle.
    """
    if b < 2 or x < 1:
        raise ValueError("Require base >= 2 and positive increment")
    a = x
    while gcd(a, b) > 1:
        a //= gcd(a, b)
    h = x // a
    unseen, admitted = set(range(1, a+1)), set()
    while unseen:
        t = next(iter(unseen))
        orbit = []
        while t in unseen:
            orbit.append(t)
            unseen.remove(t)
            t = (b*t-1) % a + 1
        candidates = set()
        for r in orbit:
            d = (-r * pow(a, -1, b)) % b
            candidates.update(h*(r+j*a) for j in range(d))
        if all(z % b for z in candidates):
            admitted.update(candidates)
    return admitted


def track(x: int, b: int) -> list[int]:
    """The original digit-sum track: coprime positive x, start at 1.
    Use track_scene for an arbitrary increment or start, including escape.
    """
    if b < 2 or x < 1 or gcd(x, b) != 1:
        raise ValueError("The digit-sum track requires a positive coprime increment; use track_scene")
    result = track_scene(x, b)
    if result["escape"] is not None or result["prefix"]:
        raise ArithmeticError("Coprime track did not return to one")
    return result["cycle"]

RULES = {
    "period":       ("a(n) = order of b modulo n, or 0 when b and n share a factor, n = 1, 2, 3, ...",
                     lambda b, k: [0 if n == 1 else order(b, n) for n in range(1, k + 1)]),
    "period-coprime": ("a(n) = order of b modulo n, for n coprime to b, n >= 2 (the period of 1/n)",
                     lambda b, k: [order(b, n) for n in _coprime_from(b, k)]),
    "cyclotomic":   ("a(d) = Phi_d(b), d = 1, 2, 3, ...",
                     lambda b, k: [cyclotomic(d, b) for d in range(1, k + 1)]),
    "full-period":  ("primes p whose expansion 1/p in base b has the longest possible period, p - 1",
                     lambda b, k: _take(b, k, lambda q: order(b, q) == q - 1)),
    "half-turn":    ("odd primes p for which -1 is a power of b modulo p (complementary halves)",
                     lambda b, k: _take(b, k, lambda q: q > 2 and order(b, q) % 2 == 0)),
    "odd-period":   ("primes p whose expansion 1/p in base b has odd period (no complementary halves)",
                     lambda b, k: _take(b, k, lambda q: order(b, q) % 2 == 1)),
    "no-fourth-root": ("odd primes p, not dividing b, for which x^4 = b has no solution modulo p",
                     lambda b, k: _take(b, k, lambda q: q > 2 and not has_fourth_root(b, q))),
    "fourth-root":  ("primes p, not dividing b, for which x^4 = b has a solution modulo p",
                     lambda b, k: _take(b, k, lambda q: has_fourth_root(b, q))),
    "excluded-digits": ("a(n) = number of digits that never occur in the repeating block of 1/n, n coprime to b, n >= 2",
                     lambda b, k: [len(alignments(b, n)["excluded"]) for n in _coprime_from(b, k)]),
    "separation":   ("a(n) = least positive window width distinguishing the positions of the repeating block of 1/n, n coprime to b, n >= 2",
                     lambda b, k: [alignments(b, n)["separation"] for n in _coprime_from(b, k)]),
    "separation-profile": ("a(n) = total unresolved ordered tie pairs summed across consecutive-digit widths 1..separation of the repeating block of 1/n, n coprime to b, n >= 2",
                     lambda b, k: [separation_profile(b, n)["total_ties"] for n in _coprime_from(b, k)]),
    "digit-sum":    ("a(n) = sum of the digits of the repeating block of 1/n, n coprime to b, n >= 2",
                     lambda b, k: [sum(scene(b, n)["digits"]) for n in _coprime_from(b, k)]),
    "reduction-track": ("a(n) = length of the cycle of: start at 1, add n, divide out every factor b, repeat; n coprime to b, n >= 2",
                     lambda b, k: [len(track(n, b)) for n in _coprime_from(b, k)]),
    "carrier":      ("a(n) = number of divisors d of the period of 1/n whose Phi_d(b) shares a factor with n, n coprime to b",
                     lambda b, k: [len(scene(b, n)["carries_modulus"]) for n in _coprime_from(b, k)]),
    # ---- harmonic rules: read off the prism channels of the digits -------------
    "silent-count": ("a(n) = number of silent prism channels d > 1 of the repeating block of 1/n, n coprime to b, n >= 2",
                     lambda b, k: [len(_silent_set(b, n)) for n in _coprime_from(b, k)]),
    "all-sounding": ("numbers n >= 2 coprime to b whose repeating block has period above 1 and no silent channel d > 1",
                     lambda b, k: _take_any(b, k, lambda n: order(b, n) > 1 and not _silent_set(b, n))),
    "complement":   ("numbers n > 2 coprime to b for which -1 is a power of b modulo n (complementary halves)",
                     lambda b, k: _take_any(b, k, lambda n: _half_turn(b, n))),
    "hidden-silence": ("numbers n >= 2 coprime to b with a silent channel d > 1 that complementary halves do not account for",
                     lambda b, k: _take_any(b, k, lambda n: bool(_hidden(b, n)))),
    "alternating-sum": ("a(j) = |d1 - d2 + d3 - ...| / (b + 1) over one period of 1/p, p the j-th prime greater than 3 that is 3 mod 4 and has full period in base b",
                     lambda b, k: [abs(sum((-1) ** i * x for i, x in enumerate(scene(b, p)["digits"]))) // (b + 1)
                                   for p in _take(b, k, lambda q: q % 4 == 3 and q > 3 and order(b, q) == q - 1)]),
    "class-number": ("a(j) = number of reduced binary quadratic forms of discriminant -p, p the j-th prime greater than 3 that is 3 mod 4 and has full period in base b",
                     lambda b, k: [class_number(p) for p in _take(b, k, lambda q: q % 4 == 3 and q > 3 and order(b, q) == q - 1)]),
}

SEARCH_CAP = 4_000


def _take_any(b: int, k: int, keep) -> list[int]:
    """The first k numbers n >= 2 coprime to b that satisfy `keep`, looking no
    further than SEARCH_CAP."""
    out, n = [], 2
    while len(out) < k and n < SEARCH_CAP:
        if gcd(n, b) == 1 and keep(n):
            out.append(n)
        n += 1
    return out


def _half_turn(b: int, n: int) -> bool:
    m = order(b, n)
    return m % 2 == 0 and pow(b, m // 2, n) == n - 1


def _silent_set(b: int, n: int) -> list[int]:
    s = scene(b, n)
    return [d for d in divisors(s["period"]) if d > 1 and silent(s["digits"], d)]


def _hidden(b: int, n: int) -> list[int]:
    """Silent channels d > 1 of 1/n that are not forced by complementary
    halves (those force every d > 1 dividing half the period)."""
    m = order(b, n)
    forced = set(divisors(m // 2)) if _half_turn(b, n) else set()
    return [d for d in _silent_set(b, n) if d not in forced]


def carries(b: int, n: int, n1: int) -> list[int]:
    """Split 1/n as c1/n1 + c2/n2 (n = n1 * n2, the parts coprime) and expand
    both parts in base b side by side. At each position the two partial
    remainders add up either to less than one whole or to one whole and more;
    the carry is 1 when it is more. Returns the carries over one period of
    1/n. Exactly: remainder/n = (part 1) + (part 2) - carry, at each position."""
    n2 = n // n1
    if n1 * n2 != n or min(n1, n2) < 2 or gcd(n1, n2) != 1:
        raise ValueError("need n = n1 * n2 with both parts above 1 and no common factor")
    c1, c2 = pow(n2, -1, n1), pow(n1, -1, n2)
    return [1 if (c1 * pow(b, k, n1) % n1) * n2 + (c2 * pow(b, k, n2) % n2) * n1 >= n else 0
            for k in range(order(b, n))]


def class_number(p: int) -> int:
    """Number of reduced primitive forms a x^2 + b xy + c y^2 with
    b^2 - 4ac = -p, for p = 3 (mod 4): the class number of discriminant -p,
    counted directly."""
    count, a = 0, 1
    while 3 * a * a <= p:
        for bb in range(-a + 1, a + 1):
            if (bb * bb + p) % (4 * a):
                continue
            c = (bb * bb + p) // (4 * a)
            if c < a or (a == c and bb < 0):
                continue
            if gcd(gcd(a, abs(bb)), c) == 1:
                count += 1
        a += 1
    return count


def generate(rule: str, b: int, k: int) -> list[int]:
    if b < 2 or k < 0:
        raise ValueError("need a radix of at least 2 and a nonnegative term count")
    return RULES[rule][1](b, k)


# --------------------------------------------------------------------------- #
# the local catalogue
# --------------------------------------------------------------------------- #

def diverge(rule_a: str, rule_b: str, b: int, k: int = 400) -> dict:
    """Generate k terms of each rule in base b and find where they first
    differ. This needs no catalogue: both sides are computed here. It is how a
    look-alike is told from the real thing when a catalogue lists too few
    terms to show the difference."""
    xs, ys = generate(rule_a, b, k), generate(rule_b, b, k)
    n = min(len(xs), len(ys))
    at = next((i for i in range(n) if xs[i] != ys[i]), None)
    return {"compared": n, "first_difference": None if at is None else at + 1,
            "a": None if at is None else xs[at], "b": None if at is None else ys[at]}


def _listed(a: str, row: str, take=None) -> list[int]:
    # Never filter out a bad term. That would join its neighbours and
    # change the address of every later term in both scan and index.
    # Text probes and integer comparisons need the same decimal spelling.
    if not re.fullmatch(r",(?:(?:0|-?[1-9][0-9]*),)+", row):
        raise ValueError(f"{a}: expected consecutive comma-delimited decimal integers")
    if take == 0:
        return []
    return [int(s) for s in row[1:-1].split(",", -1 if take is None else take)[:take]]


def load_terms(path: str) -> list[tuple[str, str]]:
    """[(A-number, ',t1,t2,...,')] from a stripped.gz the user supplies."""
    out = []
    ids = set()
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for i, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            a, _, row = line.strip().partition(" ")
            if not re.fullmatch(r"A[0-9]+", a) or a in ids:
                raise ValueError(f"{path}:{i}: invalid or repeated sequence identifier {a!r}")
            ids.add(a)
            row = row.strip()
            _listed(a, row, 0)
            out.append((a, row))
    if not out:
        raise ValueError(f"{path}: no listed sequences to compare")
    return out


def load_names(path: str) -> dict[str, str]:
    out = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("A"):
                a, _, rest = line.partition(" ")
                out[a] = rest.strip()
    return out


def lookup(terms: list[int], catalogue: list[tuple[str, str]]) -> list[str]:
    """A-numbers whose listed terms contain this run, anywhere."""
    needle = "," + ",".join(map(str, terms)) + ","
    return [a for a, row in catalogue if needle in row]


def long_terms(entries: str, a: str) -> list[int] | None:
    """The long list of terms of a catalogued sequence, from its b-file in a
    local copy of the OEIS data repository (github.com/oeis/oeisdata): the
    file files/Axxx/bNNNNNN.txt, lines of 'index value'. None when the
    sequence has no such file there. The term dump lists a few dozen terms of
    each sequence; a b-file can hold thousands."""
    path = os.path.join(entries, "files", a[:4], "b" + a[1:] + ".txt")
    return _read_bfile(path) if os.path.isfile(path) else None


def _read_bfile(path: str) -> list[int]:
    out = []
    previous = None
    with open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            fields = line.partition("#")[0].split()
            if not fields:
                continue
            if len(fields) != 2:
                return []
            try:
                index, value = map(int, fields)
            except ValueError:
                return []
            if previous is not None and index != previous + 1:
                return []
            out.append(value)
            previous = index
    return out


def fetched_terms(a: str, cache: str, pause: float = 1.0) -> list[int] | None:
    """Use cached terms, or fetch a b-file. An unavailable list leaves the
    listed-term comparison intact and permits a later scan to retry."""
    from http.client import IncompleteRead
    import tempfile
    import time
    import urllib.request
    path = os.path.join(cache, "b" + a[1:] + ".txt")
    if os.path.isfile(path):
        terms = _read_bfile(path)
        if terms:
            return terms
    req = urllib.request.Request(f"https://oeis.org/{a}/b{a[1:]}.txt",
                                 headers={"User-Agent": "prismatic-lens sequence comparison"})
    try:
        with urllib.request.urlopen(req, timeout=30) as reply:
            data = reply.read()
    except (OSError, IncompleteRead):
        return None
    finally:
        time.sleep(pause)
    os.makedirs(cache, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=cache) as scratch:
        candidate = os.path.join(scratch, "response")
        with open(candidate, "wb") as fh:
            fh.write(data)
        terms = _read_bfile(candidate)
        if terms:
            os.replace(candidate, path)
        return terms or None


def _residual_comparison(xs: list[int], ys: list[int]):
    """Return the common upper bound, if available, and the two observed differences."""
    if not xs or not ys:
        return None, [], []
    top = None
    if all(all(a <= b for a, b in zip(row, row[1:])) for row in (xs, ys)):
        top = min(xs[-1], ys[-1])
    sx, sy = set(xs), set(ys)
    left = [t for t in xs if t not in sy and (top is None or t <= top)]
    right = [t for t in ys if t not in sx and (top is None or t <= top)]
    return top, left, right


def residual(xs: list[int], ys: list[int]) -> tuple[list[int], list[int]]:
    """Terms observed on only one side, in their original order and multiplicity.

    Two nondecreasing samples are compared through their common upper bound.
    A decrease on either side makes this a comparison of the supplied samples.
    An empty side leaves no range to compare.
    """
    _, left, right = _residual_comparison(xs, ys)
    return left, right


_M61 = (1 << 61) - 1


def _turn(x: int, k: int) -> int:
    k %= 61
    return ((x << k) | (x >> (61 - k))) & _M61 if k else x


_STEP = 7


def fingerprint(terms: list[int], step: int = _STEP) -> int:
    """A 61-bit fingerprint of a run of terms that composes: the fingerprint
    of two runs joined is computed from the two fingerprints and the length
    of the second, without reading either run again,

        F(a + b) = turn(F(a), step x len(b)) XOR F(b).

    So sliding a window by one term costs two turns and two XORs, whatever
    the window's length. It is not a cryptographic hash; whatever it points
    at is compared term by term before it counts."""
    f = 0
    for t in terms:
        f = _turn(f, step) ^ (t % _M61)
    return f


def build_index(catalogue: list[tuple[str, str]], probe: int = 10, starts: int = 4, bits: int = 20) -> dict:
    """Every catalogued sequence's windows of `probe` terms beginning at its
    first `starts` positions, laid out so that a run of terms computes its own
    address. Two passes and no stored pointers: the first pass counts how many
    windows fall at each address, the counts summed are the offsets, and the
    second pass places each window's (sequence, start) at its offset. Looking
    a run up is then one address computation and one short slice, where the
    plain search reads all 400,000 rows for every run it tries."""
    from array import array
    size, mask = 1 << bits, (1 << bits) - 1
    keys = array("I")
    for a, row in catalogue:
        vals = _listed(a, row, probe + starts - 1)
        for s in range(starts):
            keys.append(fingerprint(vals[s:s + probe]) & mask if len(vals) >= s + probe else size)
    count = array("I", bytes(4 * (size + 2)))
    for k in keys:
        count[k + 1] += 1
    for k in range(1, size + 2):                      # counts become offsets
        count[k] += count[k - 1]
    place = array("I", count)
    entries = array("I", bytes(4 * len(keys)))
    for e, k in enumerate(keys):
        entries[place[k]] = e
        place[k] += 1
    return {"offsets": count, "entries": entries, "probe": probe, "starts": starts, "mask": mask,
            "bits": bits, "num_sequences": len(catalogue), "catalogue_digest": _catalogue_digest(catalogue)}


def _catalogue_digest(catalogue: list[tuple[str, str]]) -> bytes:
    """Identify the ordered catalogue rows independently of the gzip container."""
    digest = hashlib.sha256()
    for entry, terms in catalogue:
        for field in (entry, terms):
            raw = field.encode("utf-8")
            digest.update(struct.pack("<Q", len(raw)))
            digest.update(raw)
    return digest.digest()


# --------------------------------------------------------------------------- #
# fold-form verification and flat-file in-place index
# --------------------------------------------------------------------------- #

_SYN7 = tuple(
    (bin(v & 0x55).count("1") & 1)
    | ((bin(v & 0x66).count("1") & 1) << 1)
    | ((bin(v & 0x78).count("1") & 1) << 2)
    for v in range(128)
)


def fold_form_pass(data: bytes | bytearray | memoryview) -> tuple[list[tuple[int, int]], int]:
    """One forward fold-form pass over a byte sequence.

    Maintains an 8-bit XOR accumulator `acc` and a segment length `seg_len`.
    Whenever the low 7 bits of `acc` land in the [7,4,3] Hamming null space
    (syndrome 0 under parity masks 0x55, 0x66, 0x78), emit `(seg_len, acc)`,
    re-enter the segment length into the accumulator (`acc ^= seg_len & 0xFF`),
    and reset `seg_len` to 0. Returns `(junctions, final_acc)`."""
    syn7 = _SYN7
    acc = 0
    seg_len = 0
    junctions: list[tuple[int, int]] = []
    for b in data:
        acc ^= b
        seg_len += 1
        if syn7[acc & 0x7F] == 0:
            junctions.append((seg_len, acc))
            acc ^= seg_len & 0xFF
            seg_len = 0
    return junctions, acc


def fold_form_reverse_verify(data: bytes | bytearray | memoryview,
                             junctions: list[tuple[int, int]],
                             final_acc: int) -> bool:
    """Verify a fold-form junction tape by walking `data` backward from its end
    to byte 0: undoing every tail byte, checking no zero-syndrome junction was
    missed inside a segment or tail, undoing each length re-entry, and arriving
    back at accumulator 0 at byte 0."""
    syn7 = _SYN7
    n = len(data)
    total = 0
    for seg_len, j_acc in junctions:
        if seg_len <= 0 or j_acc < 0 or j_acc > 0xFF:
            return False
        total += seg_len
    if total > n or final_acc < 0 or final_acc > 0xFF:
        return False

    rev = final_acc
    for pos in range(n - 1, total - 1, -1):
        if syn7[rev & 0x7F] == 0:
            return False
        rev ^= data[pos]

    pos = total
    for seg_len, j_acc in reversed(junctions):
        rev ^= seg_len & 0xFF
        if rev != j_acc or syn7[rev & 0x7F] != 0:
            return False
        start = pos - seg_len
        for idx in range(pos - 1, start - 1, -1):
            rev ^= data[idx]
            if idx > start and syn7[rev & 0x7F] == 0:
                return False
        pos = start
    return rev == 0


def fold_form_run(data: bytes | bytearray | memoryview, max_passes: int = 16) -> dict:
    """Container-bound recursive fold-form contraction: re-fold each pass's
    interleaved 2-byte `(seg_len & 0xFF, acc)` junction tape until it shrinks
    below 2 bytes or stops shrinking (`len(tape) >= len(cur)`)."""
    cur = bytes(data)
    passes: list[tuple[int, int, int]] = []
    root_tape = b""
    root_acc = 0
    for _ in range(max_passes):
        junctions, final_acc = fold_form_pass(cur)
        tape = bytes(val for seg_len, acc in junctions for val in (seg_len & 0xFF, acc))
        passes.append((len(cur), len(junctions), final_acc))
        root_tape, root_acc = tape, final_acc
        if len(tape) < 2 or len(tape) >= len(cur):
            break
        cur = tape
    return {"passes": passes, "root_tape": root_tape, "root_acc": root_acc, "depth": len(passes)}


_INDEX_MAGIC = b"PRISMIDX"
_INDEX_VERSION = 2
_INDEX_PAGE = 4096
_INDEX_HEADER = struct.Struct("<8sHHHHIIIIQQQQ")
_INDEX_JUNCTION = struct.Struct("<IB3x")


def _align16(n: int) -> int:
    return (n + 15) & ~15


def _page_digests(view: memoryview, start: int, end: int) -> bytes:
    """One 4-byte little-endian GF(2) CRC-32 digest per 4096-byte page of `view[start:end]`."""
    out = bytearray()
    for pos in range(start, end, _INDEX_PAGE):
        out.extend(struct.pack("<I", zlib.crc32(view[pos:min(pos + _INDEX_PAGE, end)]) & 0xFFFFFFFF))
    return bytes(out)


class FlatIndex:
    """A flat-file content-addressed index read directly in place via `mmap`.

    Nothing in `offsets` or `entries` is copied or deserialized into Python
    objects on open: every bucket lookup reads its start/end offsets and entry
    slice straight from the mapped file."""

    def __init__(self, path: str, verify: bool = True, *, catalogue=None) -> None:
        self.path = path
        self._fh = open(path, "rb")
        self._mm: mmap.mmap | None = None
        try:
            size = os.fstat(self._fh.fileno()).st_size
            if size < _INDEX_HEADER.size:
                raise ValueError(f"flat index too small ({size} bytes): {path}")
            self._mm = mmap.mmap(self._fh.fileno(), 0, access=mmap.ACCESS_READ)
            (magic, version, probe, starts, bits, num_sequences, num_entries,
             fold_junctions, fold_meta, offsets_off, entries_off, fold_off,
             file_size) = _INDEX_HEADER.unpack_from(self._mm, 0)
            if magic != _INDEX_MAGIC:
                raise ValueError(f"bad flat index magic {magic!r} in {path}")
            if version not in (1, _INDEX_VERSION):
                raise ValueError(f"unsupported flat index version {version} in {path}")
            if file_size != size:
                raise ValueError(f"flat index size mismatch: header says {file_size}, file has {size}")
            if probe < 1 or starts < 1 or bits < 1 or bits > 28:
                raise ValueError(f"invalid flat index geometry (probe={probe}, starts={starts}, bits={bits})")
            if num_entries != num_sequences * starts:
                raise ValueError(f"flat index entry count mismatch: {num_entries} != {num_sequences} * {starts}")
            offsets_bytes = 4 * ((1 << bits) + 2)
            entries_bytes = 4 * num_entries
            fold_bytes = _INDEX_JUNCTION.size * fold_junctions
            digest_size = 32 if version == 2 else 0
            if (offsets_off != _INDEX_HEADER.size + digest_size
                    or entries_off < _align16(offsets_off + offsets_bytes)
                    or fold_off < _align16(entries_off + entries_bytes)
                    or fold_off + fold_bytes != file_size):
                raise ValueError(f"corrupt flat index section layout in {path}")
            sentinel = struct.unpack_from("<I", self._mm, offsets_off + offsets_bytes - 4)[0]
            if sentinel != num_entries:
                raise ValueError(f"flat index sentinel {sentinel} != num_entries {num_entries}")

            self.probe = probe
            self.starts = starts
            self.bits = bits
            self.mask = (1 << bits) - 1
            self.num_sequences = num_sequences
            self.num_entries = num_entries
            self.fold_junctions = fold_junctions
            self.fold_final_acc = fold_meta & 0xFF
            self.fold_depth = (fold_meta >> 8) & 0xFF
            self.fold_root_acc = (fold_meta >> 16) & 0xFF
            self.offsets_off = offsets_off
            self.entries_off = entries_off
            self.fold_off = fold_off
            self.file_size = file_size

            if verify and not self.verify_fold():
                raise ValueError(f"flat index failed fold-form reverse-walk verification: {path}")
            if catalogue is not None:
                if self.num_sequences != len(catalogue):
                    raise ValueError(f"flat index holds {self.num_sequences} sequences, catalogue has {len(catalogue)}")
                if version == 2:
                    matches = self._mm[_INDEX_HEADER.size:offsets_off] == _catalogue_digest(catalogue)
                else:
                    # Legacy files have no source identity. Compare the actual row placements.
                    expected = build_index(catalogue, probe, starts, bits)
                    with memoryview(self._mm) as mv:
                        matches = (mv[offsets_off:offsets_off + offsets_bytes] == _le_u32_bytes(expected["offsets"])
                                   and mv[entries_off:entries_off + entries_bytes] == _le_u32_bytes(expected["entries"]))
                if not matches:
                    raise ValueError("flat index does not match this catalogue; build a new index for these rows")
        except Exception:
            self.close()
            raise

    def verify_fold(self) -> bool:
        """Verify the mapped offsets + entries arena against the stored
        fold-form junction tape by walking its 4096-byte page digests backward."""
        if self._mm is None:
            raise ValueError("flat index is closed")
        with memoryview(self._mm) as mv:
            digests = _page_digests(mv, _INDEX_HEADER.size, self.fold_off)
        junctions = [
            _INDEX_JUNCTION.unpack_from(self._mm, self.fold_off + i * _INDEX_JUNCTION.size)
            for i in range(self.fold_junctions)
        ]
        return fold_form_reverse_verify(digests, junctions, self.fold_final_acc)

    def bucket(self, k: int) -> tuple[int, ...]:
        """Return the entry ids stored in bucket `k`, read directly in place."""
        if self._mm is None:
            raise ValueError("flat index is closed")
        lo, hi = struct.unpack_from("<II", self._mm, self.offsets_off + 4 * k)
        if hi <= lo:
            return ()
        return struct.unpack_from(f"<{hi - lo}I", self._mm, self.entries_off + 4 * lo)

    def close(self) -> None:
        if self._mm is not None:
            self._mm.close()
            self._mm = None
        if self._fh is not None:
            self._fh.close()
            self._fh = None

    def __enter__(self) -> FlatIndex:
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()


def _le_u32_bytes(arr) -> bytes:
    if sys.byteorder == "little":
        return arr.tobytes()
    from array import array
    copy = array("I", arr)
    copy.byteswap()
    return copy.tobytes()


def write_index(index: dict, path: str) -> dict:
    """Write an in-memory index to disk as one 16-byte-aligned flat binary file
    with a fold-form junction tape over its 4096-byte pages."""
    offsets = index["offsets"]
    entries = index["entries"]
    probe = index["probe"]
    starts = index["starts"]
    bits = index.get("bits") or ((index["mask"] + 1).bit_length() - 1)
    num_entries = len(entries)
    num_sequences = index.get("num_sequences", num_entries // starts)

    off_raw = _le_u32_bytes(offsets)
    ent_raw = _le_u32_bytes(entries)
    off_pad = bytes(_align16(len(off_raw)) - len(off_raw))
    ent_pad = bytes(_align16(len(ent_raw)) - len(ent_raw))

    # A caller supplying an older in-memory index can still write a version 1 file.
    catalogue_digest = index.get("catalogue_digest", b"")
    offsets_off = _INDEX_HEADER.size + len(catalogue_digest)
    entries_off = offsets_off + len(off_raw) + len(off_pad)
    fold_off = entries_off + len(ent_raw) + len(ent_pad)

    body = catalogue_digest + off_raw + off_pad + ent_raw + ent_pad
    with memoryview(body) as mv:
        digests = _page_digests(mv, 0, len(body))
    junctions, final_acc = fold_form_pass(digests)
    run = fold_form_run(digests)
    fold_raw = b"".join(_INDEX_JUNCTION.pack(seg_len, acc) for seg_len, acc in junctions)
    file_size = fold_off + len(fold_raw)
    fold_meta = (final_acc & 0xFF) | ((run["depth"] & 0xFF) << 8) | ((run["root_acc"] & 0xFF) << 16)

    header = _INDEX_HEADER.pack(
        _INDEX_MAGIC, _INDEX_VERSION if catalogue_digest else 1, probe, starts, bits,
        num_sequences, num_entries, len(junctions), fold_meta,
        offsets_off, entries_off, fold_off, file_size,
    )
    tmp_path = f"{path}.tmp.{os.getpid()}"
    with open(tmp_path, "wb") as fh:
        fh.write(header)
        fh.write(body)
        fh.write(fold_raw)
    os.replace(tmp_path, path)
    return {
        "path": path,
        "file_size": file_size,
        "num_sequences": num_sequences,
        "num_entries": num_entries,
        "pages": (len(body) + _INDEX_PAGE - 1) // _INDEX_PAGE,
        "fold_junctions": len(junctions),
        "fold_depth": run["depth"],
        "fold_final_acc": final_acc,
    }


def open_index(path: str, verify: bool = True, *, catalogue=None) -> FlatIndex:
    """Open a mapped index. Supply the catalogue to check that its row placements apply."""
    return FlatIndex(path, verify=verify, catalogue=catalogue)


def index_lookup(index: dict | FlatIndex, catalogue: list[tuple[str, str]], run: list[int], key: int | None = None):
    """(row number, start) of every indexed window equal to `run`, verified term by term."""
    if isinstance(index, FlatIndex):
        k = (fingerprint(run) if key is None else key) & index.mask
        bucket = index.bucket(k)
        starts = index.starts
    else:
        k = (fingerprint(run) if key is None else key) & index["mask"]
        bucket = index["entries"][index["offsets"][k]:index["offsets"][k + 1]]
        starts = index["starts"]
    out = []
    for e in bucket:
        r, s = divmod(e, starts)
        if _listed(*catalogue[r], take=s + len(run))[s:] == run:
            out.append((r, s))
    return out


def where(terms: list[int], catalogue: list[tuple[str, str]], index: dict | FlatIndex, enough: int = 20) -> list[dict]:
    """Compare every rule start with each indexed start in a catalogue row.

    A hit requires agreement over the entire overlap, at least `enough`
    terms, and informative values. Either list can end first. The returned
    positions are one-based within the generated list and the listed row.
    """
    probe = index.probe if isinstance(index, FlatIndex) else index["probe"]
    out = []
    if len(terms) < probe:
        return out
    f = fingerprint(terms[:probe])
    for j in range(len(terms) - probe + 1):
        if j:
            # slide the window: take out the term that left (it had been turned probe - 1 times), turn, add the new one
            f = _turn(f ^ _turn(terms[j - 1] % _M61, _STEP * (probe - 1)), _STEP) ^ (terms[j + probe - 1] % _M61)
        for r, s in index_lookup(index, catalogue, terms[j:j + probe], f):
            theirs = _listed(*catalogue[r])[s:]
            n = min(len(theirs), len(terms) - j)
            if n >= enough and theirs[:n] == terms[j:j + n] and not says_little(terms, j, n):
                out.append({"a": catalogue[r][0], "ours_from": j + 1, "theirs_from": s + 1, "agree": n})
    return out


def confront(terms: list[int], catalogue: list[tuple[str, str]], probe: int = 10,
             skips: tuple[int, ...] = (0, 1, 2, 3), extend=None, *, enough: int = 20) -> list[dict]:
    """Every catalogued sequence that contains a run of `probe` of our terms,
    compared with ours term by term for as far as both go.

    A short run can sit inside a sequence that is different further on, and a
    sequence that is the same can start one or two terms later than ours. So
    the probe is tried from each of the first few positions, and each hit is
    then laid beside our terms: `agree` counts the terms that match from the
    start of the probe, `overlap` is how many could be compared, and
    `differs_at` is the index in OUR list of the first disagreement, or None.

    `extend`, when given, is a function from an A-number to that sequence's
    long list of terms (or None). The comparison then runs against the long
    list, which is what tells a sequence from a look-alike: a run of ten small
    numbers is shared by hundreds of unrelated sequences. `source` records
    which list was used, and `theirs_at` what their term was at the first
    disagreement.
    """
    hits = []
    extensions = {}
    # Twenty listed terms already qualify a late start for a longer lookup.
    # A lower verdict threshold makes shorter starts consequential as well.
    late_lookup_minimum = min(20, enough)
    for skip in skips:
        run = terms[skip:skip + probe]
        if len(run) < probe:
            break
        needle = "," + ",".join(map(str, run)) + ","
        for a, row in catalogue:
            if needle not in row:
                continue
            theirs = _listed(a, row)
            for at in range(len(theirs) - probe + 1):
                if theirs[at:at + probe] != run:
                    continue
                observed = theirs
                source = "listed"
                overlap = min(len(terms) - skip, len(observed) - at)
                agree = probe
                while agree < overlap and terms[skip + agree] == observed[at + agree]:
                    agree += 1
                if extend and agree == overlap < len(terms) - skip and (at <= 3 or agree >= late_lookup_minimum):
                    if a not in extensions:
                        extensions[a] = _shared_extension(theirs, extend(a), len(terms))
                    if len(extensions[a]) > len(theirs):
                        observed = extensions[a]
                        source = "long"
                        overlap = min(len(terms) - skip, len(observed) - at)
                        while agree < overlap and terms[skip + agree] == observed[at + agree]:
                            agree += 1
                differs = agree < overlap
                hits.append({"a": a, "skip": skip, "at": at, "agree": agree,
                             "differs_at": skip + agree if differs else None,
                             "theirs_at": observed[at + agree] if differs else None,
                             "overlap": overlap, "source": source})
    return sorted(hits, key=lambda h: (h["differs_at"] is not None, -h["agree"]))


def _shared_extension(listed, longer, extra_limit):
    """Terms after the full catalogue row that agree at every placement."""
    width = len(listed)
    if not longer or len(longer) <= width:
        return listed
    starts = [i for i in range(len(longer) - width + 1) if longer[i:i + width] == listed]
    result = listed.copy()
    if starts:
        for j in range(width, min(len(longer) - starts[-1], width + extra_limit)):
            term = longer[starts[0] + j]
            if any(longer[i + j] != term for i in starts):
                break
            result.append(term)
    return result


def _examples_by_entry(hits):
    """One representative for each of the first three matching catalogue entries."""
    examples = {}
    for h in hits:  # confront orders successful placements by decreasing overlap
        examples.setdefault(h["a"], h)
        if len(examples) == 3:
            break
    return list(examples.values())


def verdict(hits: list[dict], enough: int = 20, terms: list[int] | None = None, slack: int = 3) -> str:
    """Classify this rule and base using the supplied finite comparisons.

    TOO_FEW_TERMS   No terms were generated.
    CONSTANT   The supplied terms contain one distinct value.
    AGREES     At least one untied placement agrees over its full overlap,
               reaches `enough` terms and passes the frequency threshold.
    TIED       All placements meeting those criteria have competing rules.
    UNDECIDED  With no qualifying placement, an agreement through the
               available terms remains within `slack` of the catalogue start.
    ABSENT     All other outcomes, including a short match deep in a row.

    A finite verdict describes this catalogue, these starts and these terms.
    """
    if terms == []:
        return "TOO_FEW_TERMS"
    if terms is not None and len(set(terms)) == 1:
        return "CONSTANT"
    same = [h for h in hits if h["differs_at"] is None]
    strong = [h for h in same if h["agree"] >= enough
              and not (terms is not None and says_little(terms, h["skip"], h["agree"]))]
    if any(not h.get("tied") for h in strong):
        return "AGREES"
    if strong:
        return "TIED"
    if any(h["at"] <= slack for h in same):
        return "UNDECIDED"
    return "ABSENT"


def says_little(terms: list[int], start: int, length: int, bits: int = 40) -> bool:
    """Score a run using the empirical frequencies in the supplied rule terms.

    Under independent draws from those frequencies, the weight of the run
    is the product of its term frequencies. Compare that weight with
    2**(-bits) using integers. The score makes no distributional claim
    about actual catalogue rows or about terms beyond the sample.
    """
    count: dict[int, int] = {}
    for t in terms:
        count[t] = count.get(t, 0) + 1
    weight = 1
    for t in terms[start:start + length]:
        weight *= count[t]
    return (weight << bits) > len(terms) ** length


def mark_ties(per_rule: dict[str, tuple[list[int], list[dict]]], enough: int = 20) -> None:
    """For one base: `per_rule` maps each rule to (its terms, its hits). When
    one catalogued sequence matches two rules to the end of its terms, and
    the two rules' own lists are not the same list, the catalogued terms
    cannot say which rule it is. Each such hit is given 'tied': the other
    rules, each with the term at which it parts from this one."""
    claims: dict[str, list[tuple[str, dict]]] = {}
    for rule, (_, hits) in per_rule.items():
        for h in hits:
            if h["differs_at"] is None and h["agree"] >= enough and not says_little(per_rule[rule][0], h["skip"], h["agree"]):
                claims.setdefault(h["a"], []).append((rule, h))
    for claimed in claims.values():
        for rule, h in claimed:
            mine = per_rule[rule][0]
            others = []
            for rule2 in dict.fromkeys(r for r, _ in claimed):
                theirs = per_rule[rule2][0]
                part = next((i for i in range(min(len(mine), len(theirs))) if mine[i] != theirs[i]), None)
                if rule2 != rule and part is not None:
                    others.append((rule2, part + 1))
            if others:
                h["tied"] = others


# --------------------------------------------------------------------------- #
# LODA assembly interpreter (bounded pure-Python, arbitrary precision)
# --------------------------------------------------------------------------- #

_LODA_ARITH_OPS = {
    "mov", "add", "sub", "trn", "mul", "div", "dif", "dir", "mod", "pow",
    "gcd", "lex", "bin", "fac", "log", "nrt", "dgs", "dgr",
    "equ", "neq", "leq", "geq", "min", "max", "ban", "bor", "bxo",
}
_LODA_REGION_OPS = {"clr", "fil", "rol", "ror"}


def _loda_tdiv(a: int, b: int) -> int:
    """Truncated integer division toward zero, matching loda-cpp BigNumber."""
    if b == 0:
        raise ValueError("LODA division by zero")
    q = abs(a) // abs(b)
    return -q if (a < 0) ^ (b < 0) else q


def _loda_tmod(a: int, b: int) -> int:
    return a - _loda_tdiv(a, b) * b


def _loda_div_if(a: int, b: int) -> int:
    if b == 0:
        return a
    q = _loda_tdiv(a, b)
    return q if q * b == a else a


def _loda_dir(a: int, b: int) -> int:
    if b == 0 or abs(b) <= 1 or a == 0:
        return a
    while True:
        r = _loda_div_if(a, b)
        if abs(r) == abs(a):
            return a
        a = r


def _loda_lex(a: int, b: int) -> int:
    if abs(b) <= 1 or a == 0:
        return 0
    aa, bb, r = abs(a), abs(b), 0
    while aa % bb == 0:
        aa //= bb
        r += 1
    return r


def _loda_bin(n: int, k: int) -> int:
    from math import comb
    sign = 1
    if n < 0:
        if k >= 0:
            sign = -1 if (k & 1) else 1
            n = k - (n + 1)
        elif n >= k:
            sign = -1 if ((n - k) & 1) else 1
            n, k = -(k + 1), n - k
        else:
            return 0
    if k < 0 or n < k:
        return 0
    if min(k, n - k) > 10_000:
        raise ValueError("LODA bin operand exceeds bounded work cap")
    return sign * comb(n, k)


def _loda_fac(n: int, k: int) -> int:
    d = 1
    if k < 0:
        k = -k
        d = -1
    if k > 20_000:
        raise ValueError("LODA fac operand exceeds bounded work cap")
    res = 1
    for _ in range(k):
        res *= n
        if res == 0:
            return 0
        n += d
    return res


def _loda_pow(a: int, b: int) -> int:
    if a == 1:
        return 1
    if a == -1:
        return -1 if (b & 1) else 1
    if a == 0:
        if b > 0:
            return 0
        if b == 0:
            return 1
        raise ValueError("LODA zero raised to negative power")
    if b < 0:
        return 0
    if b > 10_000 and abs(a) > 1:
        raise ValueError("LODA exponent exceeds bounded work cap")
    return pow(a, b)


def _loda_log(a: int, b: int) -> int:
    if a < 1 or b < 2:
        raise ValueError("LODA log domain error")
    m, res = 1, 0
    while m * b <= a:
        m *= b
        res += 1
    return res


def _loda_nrt(a: int, b: int) -> int:
    from math import isqrt
    if a < 0 or b < 1:
        raise ValueError("LODA nrt domain error")
    if a <= 1 or b == 1:
        return a
    if b == 2:
        return isqrt(a)
    lo, hi = 1, a
    while lo <= hi:
        mid = (lo + hi) // 2
        if (mid.bit_length() - 1) * b >= a.bit_length():
            hi = mid - 1
            continue
        p = pow(mid, b)
        if p == a:
            return mid
        if p < a:
            lo = mid + 1
        else:
            hi = mid - 1
    return hi


def _loda_dgs(a: int, b: int) -> int:
    if b < 2:
        raise ValueError("LODA dgs base < 2")
    sign = -1 if a < 0 else 1
    aa, r = abs(a), 0
    while aa > 0:
        aa, d = divmod(aa, b)
        r += d
    return sign * r


def _loda_dgr(a: int, b: int) -> int:
    if b < 2:
        raise ValueError("LODA dgr base < 2")
    if a == 0:
        return 0
    sign = -1 if a < 0 else 1
    return sign * (1 + ((abs(a) - 1) % (b - 1)))


def _parse_loda_operand(tok: str) -> tuple[str, int]:
    t = tok.strip()
    if t.startswith("$$"):
        mode, rest = "indirect", t[2:]
    elif t.startswith("$"):
        mode, rest = "direct", t[1:]
    else:
        try:
            return ("const", int(t))
        except ValueError as exc:
            raise ValueError(f"invalid LODA operand: {tok!r}") from exc
    if not rest.isdigit():
        raise ValueError(f"invalid LODA register index: {tok!r}")
    return (mode, int(rest))


def _parse_loda(program: str) -> tuple[int, list[tuple]]:
    offset = 0
    raw_lines: list[str] = []
    for raw in program.splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line:
            continue
        if line.startswith("#"):
            parts = line[1:].strip().split()
            if len(parts) != 2 or parts[0] not in {"offset", "inputs", "outputs"}:
                raise ValueError(f"invalid LODA directive: {line!r}")
            try:
                val = int(parts[1])
            except ValueError as exc:
                raise ValueError(f"invalid LODA directive integer: {line!r}") from exc
            if parts[0] == "offset":
                offset = val
            continue
        for seg in line.split("|"):
            s = seg.strip()
            if s:
                raw_lines.append(s)

    ops: list[tuple] = []
    loop_stack: list[int] = []
    for stmt in raw_lines:
        parts = stmt.split(None, 1)
        op = parts[0].lower()
        rest = parts[1].strip() if len(parts) > 1 else ""
        if op in {"nop", "lpe", "dbg"}:
            if rest:
                raise ValueError(f"LODA {op} takes no operands: {stmt!r}")
            if op == "lpe":
                if not loop_stack:
                    raise ValueError("LODA unmatched lpe")
                loop_stack.pop()
            ops.append((op, None, None))
            continue
        if op == "lpb":
            if not rest:
                raise ValueError("LODA lpb requires a target operand")
            args = [x.strip() for x in rest.split(",")]
            if len(args) > 2:
                raise ValueError(f"LODA lpb takes 1 or 2 operands: {stmt!r}")
            tgt = _parse_loda_operand(args[0])
            src = _parse_loda_operand(args[1]) if len(args) == 2 else ("const", 1)
            if tgt[0] == "const":
                raise ValueError(f"LODA lpb target cannot be constant: {stmt!r}")
            if len(loop_stack) >= 100:
                raise ValueError("LODA loop nesting exceeds maximum depth 100")
            loop_stack.append(len(ops))
            ops.append((op, tgt, src))
            continue
        if op not in _LODA_ARITH_OPS and op not in _LODA_REGION_OPS and op != "seq":
            raise ValueError(f"unsupported LODA opcode: {op!r}")
        args = [x.strip() for x in rest.split(",")]
        if len(args) != 2 or not args[0] or not args[1]:
            raise ValueError(f"LODA {op} requires two operands: {stmt!r}")
        tgt = _parse_loda_operand(args[0])
        src = _parse_loda_operand(args[1])
        if tgt[0] == "const":
            raise ValueError(f"LODA {op} target cannot be constant: {stmt!r}")
        ops.append((op, tgt, src))
    if loop_stack:
        raise ValueError("LODA unclosed lpb block")
    return offset, ops


def _eval_loda_arith(op: str, a: int, b: int) -> int:
    if op == "mov":
        return b
    if op == "add":
        return a + b
    if op == "sub":
        return a - b
    if op == "trn":
        return a - b if a > b else 0
    if op == "mul":
        return a * b
    if op == "div":
        return _loda_tdiv(a, b)
    if op == "dif":
        return _loda_div_if(a, b)
    if op == "dir":
        return _loda_dir(a, b)
    if op == "mod":
        return _loda_tmod(a, b)
    if op == "pow":
        return _loda_pow(a, b)
    if op == "gcd":
        return gcd(abs(a), abs(b))
    if op == "lex":
        return _loda_lex(a, b)
    if op == "bin":
        return _loda_bin(a, b)
    if op == "fac":
        return _loda_fac(a, b)
    if op == "log":
        return _loda_log(a, b)
    if op == "nrt":
        return _loda_nrt(a, b)
    if op == "dgs":
        return _loda_dgs(a, b)
    if op == "dgr":
        return _loda_dgr(a, b)
    if op == "equ":
        return 1 if a == b else 0
    if op == "neq":
        return 1 if a != b else 0
    if op == "leq":
        return 1 if a <= b else 0
    if op == "geq":
        return 1 if a >= b else 0
    if op == "min":
        return a if a < b else b
    if op == "max":
        return a if a > b else b
    if op == "ban":
        return a & b
    if op == "bor":
        return a | b
    if op == "bxo":
        return a ^ b
    raise ValueError(f"unexpected LODA op: {op!r}")


def _loda_exec_ops(ops: list[tuple], n: int, max_steps: int, max_memory: int,
                   seq_lookup=None) -> tuple[int, int]:
    mem: dict[int, int] = {0: n} if n != 0 else {}

    def get_addr(operand: tuple[str, int]) -> int:
        mode, val = operand
        if mode == "direct":
            addr = val
        elif mode == "indirect":
            addr = mem.get(val, 0)
        else:
            raise ValueError("LODA constant has no memory address")
        if addr < 0 or addr >= max_memory:
            raise ValueError(f"LODA memory index out of bounds: {addr}")
        return addr

    def get_val(operand: tuple[str, int]) -> int:
        mode, val = operand
        if mode == "const":
            return val
        return mem.get(get_addr(operand), 0)

    def set_val(operand: tuple[str, int], val: int) -> None:
        addr = get_addr(operand)
        if val == 0:
            mem.pop(addr, None)
        else:
            mem[addr] = val

    def mem_range(start: int, length: int) -> range:
        lo, hi = (start, start + length) if length > 0 else (start + length + 1, start + 1)
        if abs(length) > max_memory:
            raise ValueError(f"LODA region length exceeds max_memory: {length}")
        if lo < 0 or hi > max_memory:
            raise ValueError(f"LODA region out of bounds: [{lo}, {hi})")
        return range(lo, hi)

    loop_stack: list[tuple[int, dict[int, int], list[int], int]] = []
    pc = 0
    steps = 0
    num_ops = len(ops)
    while pc < num_ops:
        op, tgt, src = ops[pc]
        pc_next = pc + 1
        if op == "nop" or op == "dbg":
            if op == "nop":
                pc = pc_next
                continue
        elif op == "lpb":
            start = get_addr(tgt)
            length = get_val(src)
            if abs(length) > max_memory:
                raise ValueError(f"LODA loop region exceeds max_memory: {length}")
            frag = [mem.get(start + i, 0) for i in range(max(0, length))] if length > 0 else []
            loop_stack.append((pc, dict(mem), frag, length))
        elif op == "lpe":
            lpb_pc, saved_mem, saved_frag, saved_len = loop_stack[-1]
            _, ltgt, lsrc = ops[lpb_pc]
            start = get_addr(ltgt)
            cur_len = min(saved_len, get_val(lsrc))
            descended = False
            if cur_len > 0:
                if start < 0 or start + cur_len > max_memory:
                    raise ValueError("LODA loop fragment out of bounds")
                for i in range(cur_len):
                    lhs = mem.get(start + i, 0)
                    if lhs < 0:
                        descended = False
                        break
                    rhs = saved_frag[i]
                    if lhs < rhs:
                        descended = True
                        break
                    if rhs < lhs:
                        descended = False
                        break
            if descended:
                new_frag = [mem.get(start + i, 0) for i in range(cur_len)]
                loop_stack[-1] = (lpb_pc, dict(mem), new_frag, cur_len)
                pc_next = lpb_pc + 1
            else:
                mem = saved_mem
                loop_stack.pop()
        elif op in _LODA_REGION_OPS:
            start = get_addr(tgt)
            length = get_val(src)
            rng = mem_range(start, length)
            if op == "clr":
                for idx in rng:
                    mem.pop(idx, None)
            elif op == "fil":
                fill_v = mem.get(start, 0)
                for idx in rng:
                    if fill_v == 0:
                        mem.pop(idx, None)
                    else:
                        mem[idx] = fill_v
            elif op == "rol" and rng.stop > rng.start:
                leftmost = mem.get(rng.start, 0)
                for idx in range(rng.start, rng.stop - 1):
                    v = mem.get(idx + 1, 0)
                    mem.pop(idx, None) if v == 0 else mem.__setitem__(idx, v)
                mem.pop(rng.stop - 1, None) if leftmost == 0 else mem.__setitem__(rng.stop - 1, leftmost)
            elif op == "ror" and rng.stop > rng.start:
                rightmost = mem.get(rng.stop - 1, 0)
                for idx in range(rng.stop - 1, rng.start, -1):
                    v = mem.get(idx - 1, 0)
                    mem.pop(idx, None) if v == 0 else mem.__setitem__(idx, v)
                mem.pop(rng.start, None) if rightmost == 0 else mem.__setitem__(rng.start, rightmost)
        elif op == "seq":
            arg_val = get_val(tgt)
            seq_id = get_val(src)
            if seq_lookup is None:
                raise ValueError(f"LODA seq A{seq_id:06d} requested without seq_lookup")
            if seq_id < 0 or arg_val < 0:
                raise ValueError(f"LODA seq A{seq_id:06d}[{arg_val}] out of bounds")
            if callable(seq_lookup):
                try:
                    val = seq_lookup(seq_id, arg_val)
                except (KeyError, IndexError) as exc:
                    raise ValueError(f"LODA seq A{seq_id:06d}[{arg_val}] unavailable") from exc
                if val is None:
                    raise ValueError(f"LODA seq A{seq_id:06d}[{arg_val}] unavailable")
            else:
                seq_key = seq_id if seq_id in seq_lookup else f"A{seq_id:06d}"
                if seq_key not in seq_lookup:
                    raise ValueError(f"LODA seq A{seq_id:06d} not found in seq_lookup")
                seq_terms = seq_lookup[seq_key]
                if arg_val >= len(seq_terms):
                    raise ValueError(
                        f"LODA seq A{seq_id:06d}[{arg_val}] out of range (have {len(seq_terms)} terms)"
                    )
                val = seq_terms[arg_val]
            set_val(tgt, val)
        else:
            set_val(tgt, _eval_loda_arith(op, get_val(tgt), get_val(src)))
        steps += 1
        if steps > max_steps:
            raise ValueError(f"LODA step limit exceeded ({max_steps})")
        pc = pc_next
    return mem.get(0, 0), steps


def run_loda(program: str, count: int = 20, offset: int | None = None,
             max_steps: int = 200_000, max_memory: int = 10_000,
             seq_lookup=None) -> list[int]:
    """Run a LODA assembly program in pure Python for `count` terms under strict
    step and memory bounds, starting at `offset` (or `#offset` in `program`, else 0)."""
    if count < 0:
        raise ValueError("LODA count must be non-negative")
    parsed_offset, ops = _parse_loda(program)
    start = parsed_offset if offset is None else offset
    return [_loda_exec_ops(ops, start + i, max_steps, max_memory, seq_lookup)[0]
            for i in range(count)]


# --------------------------------------------------------------------------- #
# self-test: each statement with a case it fails on
# --------------------------------------------------------------------------- #

def selftest() -> int:
    bad = False

    def expect(label: str, ok: bool) -> None:
        nonlocal bad
        bad = bad or not ok
        print(f"  {'ok     ' if ok else 'BROKEN '} {label}")

    expect("noncoprime reduction can cycle or escape",
           track_scene(6, 4, 2)["cycle"] == [2]
           and track_scene(6, 4, 1)["escape"] == 1
           and track_scene(2, 4, 2)["escape"] == 1)
    expect("the approach to a cycle or to escape retains the actual starting values",
           track_scene(6, 4, 26) == {"prefix": [26], "cycle": [2], "escape": None}
           and track_scene(6, 4, 6) == {"prefix": [6], "cycle": [], "escape": 3}
           and track_scene(7, 3, 7) == {"prefix": [], "cycle": [7, 14], "escape": None})
    all_tracks = True
    for b0 in range(2, 9):
        for x0 in range(1, 31):
            actual = set()
            for y0 in range(1, b0*x0+1):
                report = track_scene(x0, b0, y0)
                actual.update(report["cycle"])
                if report["escape"] is not None:
                    all_tracks &= report["escape"] % gcd(b0, x0) != 0
            all_tracks &= actual == cyclic_track_states(x0, b0)
    expect("all start outcomes and all shared-factor cyclic states", all_tracks)

    s = scene(10, 7)
    expect("1/7 in base 10: period 6, repetend 142857", s["period"] == 6 and s["repetend"] == 142857)
    expect("its spectrum is 9, 11, 111, 91 and multiplies to 999999",
           [v for _, v in s["spectrum"]] == [9, 11, 111, 91] and s["spectrum_product_is_whole"])
    expect("only Phi_6 carries the 7", s["carries_modulus"] == [6])
    rows21 = harmonics(10, 21)
    expect("in 1/21 the factors 9 and 111 share 3 with the denominator and both divide 47619; 91 shares 7 and does not",
           [(row["phi"], row["divides_block"]) for row in rows21 if row["holds_modulus"]]
           == [(9, True), (111, True), (91, False)])
    expect("its halves are complements: 142 + 857 = 999",
           s["half_turn_is_complement"] and s["halves_sum_to_all_top_digits"] and 142 + 857 == 999)
    t = scene(10, 3)
    expect("twin: 1/3 has period 1 and no complementary halves",
           t["period"] == 1 and not t["half_turn_is_complement"])
    one_place = scene(3, 2)
    expect("1/2 in base 3 has the single self-complementary digit 1 and no half-period",
           one_place["digits"] == [1] and not one_place["half_turn_is_complement"]
           and "-1 equals 1 modulo 2" in show_scene(one_place))
    u = scene(10, 37)
    expect("twin: 1/37 has odd period 3 (027) and no complementary halves",
           u["period"] == 3 and u["digits"] == [0, 2, 7] and not u["half_turn_is_complement"])
    try:
        scene(10, 6)
        expect("twin: a modulus sharing a factor with the base is refused", False)
    except ValueError:
        expect("twin: a modulus sharing a factor with the base is refused", True)
    def _refused(b, n, word):
        try:
            scene(b, n)
        except ValueError as exc:
            return word in str(exc)
        return False
    expect("twin: base 1, and a modulus of 0, 1 or below, are refused, and for that reason and not for sharing a factor",
           all(_refused(b, n, "at least 2") for b, n in ((1, 7), (10, 1), (10, 0), (10, -7), (0, 7))))
    expect("a long number is shown by its ends and its length, a short one whole",
           _short(10 ** 50 + 7) == "100000000000...000000000007 (51 digits)" and _short(142857) == "142857")
    expect("Phi_d(b) against the polynomials written out: Phi_4(b) = b^2 + 1, Phi_12(b) = b^4 - b^2 + 1",
           all(cyclotomic(4, b) == b * b + 1 and cyclotomic(12, b) == b ** 4 - b * b + 1 for b in range(2, 40)))
    expect("the product of Phi_d(b) over d dividing m is b^m - 1, for b up to 12 and m up to 24",
           all(prod(cyclotomic(d, b) for d in divisors(m)) == b ** m - 1
               for b in range(2, 13) for m in range(1, 25)))
    expect("twin: leaving one divisor out breaks that product",
           prod(cyclotomic(d, 10) for d in divisors(6) if d != 3) != 10 ** 6 - 1)
    expect("order agrees with direct powering for every base up to 12 and modulus up to 200",
           all(order(b, n) == 0 or (pow(b, order(b, n), n) == 1
               and all(pow(b, j, n) != 1 for j in range(1, order(b, n))))
               for b in range(2, 13) for n in range(2, 201)))
    cat = [("A900001", ",1,6,1,2,6,"), ("A900002", ",0,1,6,1,2,60,")]
    expect("lookup finds a run inside a row", lookup([6, 1, 2, 6], cat) == ["A900001"])
    expect("twin: a run that only shares a prefix with a longer number is not found",
           lookup([1, 2, 6], cat) == ["A900001"])
    expect("the track of 7 in base 3 is 1, 8, 5, 4, 11, 2, and the digits of 1/7 in base 3 are 0 1 0 2 1 2, which sum to 6",
           track(7, 3) == [1, 8, 5, 4, 11, 2] and scene(3, 7)["digits"] == [0, 1, 0, 2, 1, 2])
    expect("track length equals the digit sum of the block of 1/n, for every base from 2 to 12 and every coprime n up to 400",
           all(len(track(n, b)) == sum(scene(b, n)["digits"])
               for b in range(2, 13) for n in range(2, 401) if gcd(n, b) == 1))
    expect("twin: it is the digit SUM, not the period: for 1/7 in base 10 the track has 27 steps and the period is 6",
           len(track(7, 10)) == 27 and scene(10, 7)["period"] == 6)
    expect("twin: starting the same process without dividing out the base never returns",
           all((1 + j * 7) != 1 for j in range(1, 500)))
    expect("for a six-step return the channel coefficients are the four rows of the prismatic normalization",
           [channel_coefficients(d, 6) for d in (1, 2, 3, 6)]
           == [[1, 1, 1, 1, 1, 1], [1, -1, 1, -1, 1, -1], [2, -1, -1, 2, -1, -1], [2, 1, -1, -2, -1, 1]])

    def _conv(x, y, m):
        z = [0] * m
        for i, u in enumerate(x):
            for j, v in enumerate(y):
                z[(i + j) % m] += u * v
        return z
    ok_sum = ok_orth = ok_idem = True
    for m in range(1, 37):
        cs = {d: channel_coefficients(d, m) for d in divisors(m)}
        ok_sum &= [sum(c[k] for c in cs.values()) for k in range(m)] == [m] + [0] * (m - 1)
        for d in cs:
            ok_idem &= _conv(cs[d], cs[d], m) == [m * v for v in cs[d]]
            ok_orth &= all(not any(_conv(cs[d], cs[e], m)) for e in cs if e != d)
    expect("for every period up to 36: the channels sum to (period) x identity, each annihilates every other, "
           "and each applied twice is (period) x itself", ok_sum and ok_orth and ok_idem)
    # Compare the new folded evaluation with the original direct convolution
    # on signed values, repeated subperiods and non-decimal data.
    expect("folded channels agree at every origin with direct Ramanujan convolution",
           all(prism(values) == {
               d: [sum(c[k] * values[(o + k) % m] for k in range(m)) for o in range(m)]
               for d in divisors(m) for c in [channel_coefficients(d, m)]}
               for m in range(1, 49)
               for values in ([((j*j + 5*j + 3) % 17) - 8 for j in range(m)],
                              [(-1)**j for j in range(m)], [0] * m)))
    p7 = prism(scene(10, 7)["digits"])
    binary_fifteenth = scene(2, 15)
    expect("channel 4 of binary 0001 vanishes at the printed start and takes both signs at other starts",
           prism(binary_fifteenth["digits"])[4] == [0, -2, 0, 2]
           and "4 | 5  (gcd with block = 1) | 0 at the first position, nonzero elsewhere in the period"
           in show_scene(binary_fifteenth))
    expect("the digits 1 4 2 8 5 7 through the prism: channel 1 is 27 at every origin, channel 2 is -11, 11 alternating, "
           "channel 3 is silent, channel 6 is -10 -14 -4 10 14 4",
           p7 == {1: [27] * 6, 2: [-11, 11] * 3, 3: [0] * 6, 6: [-10, -14, -4, 10, 14, 4]})
    expect("and at each origin the four channels sum to six times that digit",
           [sum(p7[d][o] for d in p7) for o in range(6)] == [6 * x for x in (1, 4, 2, 8, 5, 7)])
    steps7 = [(1, 4, 2, 8, 5, 7)[(i + 1) % 6] - (1, 4, 2, 8, 5, 7)[i] for i in range(6)]
    g7 = prism(steps7)
    expect("the same channels on the steps from each digit to the next (the oriented displacement): channel 1 holds "
           "none of it, and the others sum at each position to six times the step there",
           steps7 == [3, -2, 6, -3, 2, -6] and g7[1] == [0] * 6
           and [sum(g7[d][o] for d in g7) for o in range(6)] == [6 * x for x in steps7])
    expect("twin: the digits themselves are not free of channel 1; only their steps are",
           p7[1] != [0] * 6)
    expect("twin: for 1/21 = 0.(047619), whose halves are not complements, channel 3 is not silent",
           any(prism(scene(10, 21)["digits"])[3]) and prism(scene(10, 21)["digits"])[3][0] == -9)
    small = [(b, n) for b in range(2, 13) for n in range(2, 151) if gcd(b, n) == 1]
    expect("the fast test for a silent channel agrees with computing the channel at every origin, "
           "for every base up to 12 and coprime modulus up to 150",
           all(silent(scene(b, n)["digits"], d) == (not any(vals))
               for b, n in small for d, vals in prism(scene(b, n)["digits"]).items()))
    expect("the factor 111 of 142857 is written in its digits: x^5+4x^4+2x^3+8x^2+5x+7 = (x^2+x+1)(x^3+3x^2-2x+7), "
           "and 1000+300-20+7 = 1287 = 142857/111",
           written_in_digits([1, 4, 2, 8, 5, 7], 3) == [1, 3, -2, 7] and 1287 * 111 == 142857)
    seventh_digits = scene(10, 7)["digits"]
    expect("at the printed start of 142857 the descending polynomial leaves +11 on division by x+1, "
           "and channel 2 reads -11",
           poly_divmod(seventh_digits, [1, 1])[1] == [11] and prism(seventh_digits)[2][0] == -11)
    expect("complementary halves force every channel d > 1 dividing half the period to be silent",
           all(silent(scene(b, n)["digits"], d) for b, n in small if _half_turn(b, n)
               for d in divisors(order(b, n) // 2) if d > 1))
    eleventh_digits = scene(10, 11)["digits"]
    expect("the complementary digits 09 have period two: channel 1 reads 9 at both starts "
           "and channel 2 changes sign",
           eleventh_digits == [0, 9] and prism(eleventh_digits) == {1: [9, 9], 2: [-9, 9]})
    expect("a silent channel d > 1 means Phi_d(b) divides the block",
           all(h["divides_block"] for b, n in small for h in harmonics(b, n) if h["silent"] and h["d"] > 1))
    expect("the remainders have exactly the silent channels the digits have: silence belongs to the walk, not to the "
           "numerals (for 1/7 the remainders 1 3 2 6 4 5 give 2x1 - 3 - 2 + 2x6 - 4 - 5 = 0 in channel 3)",
           all(silent(scene(b, n)["digits"], d) == silent(scene(b, n)["orbit"], d)
               for b, n in small for d in divisors(order(b, n)) if d > 1)
           and 2 * 1 - 3 - 2 + 2 * 6 - 4 - 5 == 0)
    sheared = [(b, n, h) for b, n in small if n <= 60 for h in (1, 2)]
    expect("base shear: in base b + h x n the remainders of 1/n are the same and each digit is the old digit plus "
           "h times its remainder (for 1/7, base 17 gives 2 7 4 14 9 12 = 1 4 2 8 5 7 + 1 3 2 6 4 5)",
           all(scene(b + h * n, n)["orbit"] == scene(b, n)["orbit"]
               and scene(b + h * n, n)["digits"] == [a + h * r for a, r in zip(scene(b, n)["digits"], scene(b, n)["orbit"])]
               for b, n, h in sheared)
           and scene(17, 7)["digits"] == [2, 7, 4, 14, 9, 12])
    expect("so the silent channels of 1/n depend only on the base modulo n: bases 3, 10, 17 and 24 are all silent in "
           "channel 3 for 1/7",
           all(_silent_set(b + h * n, n) == _silent_set(b, n) for b, n, h in sheared)
           and all(_silent_set(b, 7) == [3] for b in (3, 10, 17, 24)))
    regen = [(b, n, j) for b, n in small if n <= 60 for j in range(2, order(b, n)) if gcd(j, order(b, n)) == 1]
    expect("more: the silent channels depend only on the set of remainders visited, not on the order of the visit. "
           "A base that is a power of this one and visits the same remainders has the same silences "
           "(1/7 in base 5 = 10^5 mod 7 walks 1 5 4 6 2 3 and is silent in channel 3 too)",
           len(regen) > 500
           and all(_silent_set(pow(b, j, n) + n, n) == _silent_set(b, n) for b, n, j in regen)
           and scene(5, 7)["orbit"] == [1, 5, 4, 6, 2, 3] and _silent_set(5, 7) == [3])
    expect("twin: a base that leaves a different remainder walks differently: 1/7 in base 2 has period 3 and no silent channel",
           scene(2, 7)["period"] == 3 and _silent_set(2, 7) == [])
    expect("twin: channel 1 is the exception, as the proof says it must be: neither is ever silent there, and the two "
           "sums differ (27 for the digits of 1/7, 21 for its remainders)",
           sum(scene(10, 7)["digits"]) == 27 and sum(scene(10, 7)["orbit"]) == 21)
    expect("for a full-period prime p the silent channels are exactly the divisors above 1 of (p - 1)/2 "
           "(computed for every base up to 12 and prime up to 150; one half is proved, the other is a classical theorem)",
           all(_silent_set(b, n) == [d for d in divisors((n - 1) // 2) if d > 1]
               for b, n in small if is_prime(n) and n > 2 and order(b, n) == n - 1))
    expect("for a prime modulus the top channel (d = the period) always sounds",
           all(not silent(scene(b, n)["digits"], order(b, n)) for b, n in small if is_prime(n) and order(b, n) > 1))
    expect("twin: for a composite modulus it need not: 1/39 = 0.(025641) in base 10 has no complementary halves, "
           "yet channels 2 and 3 are silent, and 25641 = (x+1)(x^2+x+1)(2x+1) at x = 10",
           not _half_turn(10, 39) and _hidden(10, 39) == [2, 3]
           and written_in_digits(written_in_digits([0, 2, 5, 6, 4, 1], 3), 2) == [0, 2, 1])
    expect("no modulus up to 150 in any base up to 12 has a silent top channel",
           all(not silent(scene(b, n)["digits"], order(b, n)) for b, n in small if order(b, n) > 1))
    expect("but a composite modulus can: 1/190 and 1/215 in base 7 and 1/665 in base 12, each of period 12, are silent "
           "in channel 12 (found by searching seven bases and every modulus below 6000, which gave five cases)",
           all(order(b, n) == 12 and silent(scene(b, n)["digits"], 12) for b, n in ((7, 190), (7, 215), (12, 665))))
    split = [(b, n, q) for b, n in small if len(factor(n)) > 1
             for q in [min(p ** e for p, e in factor(n).items())]
             if order(b, q) != order(b, n) and order(b, n // q) != order(b, n)]
    expect("why: split 1/n into two coprime parts. When neither part alone has the full period, the top channel of the "
           "remainders is exactly minus n times the top channel of the carries between the two parts",
           len(split) > 100
           and all(prism(scene(b, n)["orbit"])[order(b, n)] == [-n * v for v in prism(carries(b, n, q))[order(b, n)]]
                   for b, n, q in split)
           and (order(7, 10), order(7, 19)) == (4, 3)
           and prism(scene(7, 190)["orbit"])[12] == [0] * 12 == prism(carries(7, 190, 10))[12])
    expect("twin: the condition matters. Split 190 as 2 x 95 instead: 95 has the full period 12 alone, the statement "
           "does not apply, and those carries are not silent",
           order(7, 95) == 12 and any(prism(carries(7, 190, 2))[12]))
    expect("twin: 1/407 = 1/(11 x 37) in base 10 has no part with the full period 6 either, and its top channel sounds: "
           "there the carries are not silent",
           (order(10, 407), order(10, 11), order(10, 37)) == (6, 2, 3)
           and not silent(scene(10, 407)["digits"], 6) and any(prism(carries(10, 407, 11))[6]))
    expect("silence without complementary halves begins, in base 10, at 39, 63, 69, 117, 129",
           generate("hidden-silence", 10, 5) == [39, 63, 69, 117, 129])
    seven = (2, 3, 5, 6, 7, 10, 12)
    expect("the magnitude of the alternating digit sum divided by base + 1 equals the class number "
           "for the first 40 full-period primes p > 3 congruent to 3 mod 4 in each of seven bases (Girstmair)",
           all(generate("alternating-sum", b, 40) == generate("class-number", b, 40) for b in seven))
    expect("channel 2 starts at -11 for decimal 1/7; its magnitude divided by 11 gives class number 1",
           p7[2][0] == -11 and generate("alternating-sum", 10, 1) == [1] and class_number(7) == 1 and class_number(23) == 3
           and class_number(47) == 5 and class_number(71) == 7)
    expect("twin: for a full-period prime that is 1 mod 4, such as 17, channel 2 is silent and the alternating sum is 0",
           silent(scene(10, 17)["digits"], 2) and sum((-1) ** i * x for i, x in enumerate(scene(10, 17)["digits"])) == 0)

    def _trace_rank(lengths, m, d):
        c = channel_coefficients(d, m)
        fixed = [sum(L for L in lengths if k % L == 0) for k in range(m)]
        total = sum(c[k] * fixed[k] for k in range(m))
        return total // m if total % m == 0 else None
    types = ([3, 6, 6], [1, 1, 2, 2, 2, 2, 3, 3, 6, 6], [6] * 20, [1, 2, 3, 3, 6], [4, 12, 3], [5, 10, 2, 1])
    expect("the signature of a permutation (totient(d) x cycles whose length d divides) equals the trace of its "
           "channel d divided by the return length, for six cycle types",
           all(signature(t, m)[d] == _trace_rank(t, m, d)
               for t in types for m in [lcm(*t)] for d in divisors(m)))
    expect("and the signature sums to the number of items: 3 + 2 + 6 + 4 = 15 for cycles of length 3, 6, 6",
           signature([3, 6, 6], 6) == {1: 3, 2: 2, 3: 6, 6: 4} and sum(signature([3, 6, 6], 6).values()) == 15)
    a7 = alignments(10, 7)
    expect("1/7 as a scene: digits 0, 3, 6, 9 never occur; no two positions share a digit; one digit tells positions apart",
           a7["excluded"] == [0, 3, 6, 9] and a7["ties"] == 0 and a7["separation"] == 1)
    expect("its blocks align at every width: 27 = 3 x 9, 99 = 1 x 99, 999 = 1 x 999",
           a7["blocks"] == [(1, 27, 3), (2, 99, 1), (3, 999, 1)])
    expect("every long-division step recomposes exactly: 10 r = digit x 7 + next r",
           a7["steps_recompose"] and a7["steps"][0] == (1, 1, 3))
    a21 = alignments(10, 21)
    expect("twin: 1/21 = 0.(047619): its halves sum to 666, which is not a multiple of 999, though its pairs still sum to 99",
           a21["blocks"] == [(1, 27, 3), (2, 99, 1), (3, 666, None)])
    a101 = alignments(10, 101)
    expect("twin: 1/101 = 0.(0099) needs two digits to tell positions apart, and four ordered pairs of positions share a digit",
           a101["separation"] == 2 and a101["ties"] == 4 and a101["excluded"] == [1, 2, 3, 4, 5, 6, 7, 8])
    def direct_windows(s):
        m, dg = s["period"], s["digits"]
        out = []
        for w in range(1, m + 1):
            counts = {}
            for i in range(m):
                k = tuple(dg[(i+j) % m] for j in range(w))
                counts[k] = counts.get(k, 0) + 1
            out.append(sum(c*(c-1) for c in counts.values()))
            if out[-1] == 0:
                return out
        return out

    expect("every window ambiguity count equals independent literal digit observation",
           all(separation_profile(b, n)["ties_by_width"] == direct_windows(scene(b, n))
               and scene(b, n)["digits"] == digits(scene(b, n)["repetend"], b, order(b, n))
               for b, n in small))
    sp7, sp101, sp999, sp1001 = (separation_profile(10, n) for n in (7, 101, 999, 1001))
    expect("separation profile tracks unresolved ties U_w across widths with U_w + E_w = m(m-1) at every step: "
           "1/7 is [0], 1/101 is [4, 0], 1/1001 is [12, 4, 0] (sum 16)",
           sp7["ties_by_width"] == [0] and sp7["total_ties"] == 0
           and sp101["ties_by_width"] == [4, 0] and sp101["resolved_by_step"] == [4]
           and sp1001["ties_by_width"] == [12, 4, 0] and sp1001["total_ties"] == 16 and sp1001["resolved_by_step"] == [8, 4]
           and all(
               p["conservation_holds"]
               and p["ties_by_width"][-1] == 0
               and p["ties_by_width"][0] == alignments(b, n)["ties"]
               and p["separation"] == alignments(b, n)["separation"]
               and all(p["ties_by_width"][i] >= p["ties_by_width"][i + 1] for i in range(len(p["ties_by_width"]) - 1))
               for b, n in small for p in [separation_profile(b, n)]
           ))
    expect("twin: two moduli with the same separation width 2 can have different separation-profile totals "
           "(1/999 = 0.(001) has total 2, 1/101 = 0.(0099) has total 4)",
           sp999["separation"] == sp101["separation"] == 2 and sp999["total_ties"] == 2 != sp101["total_ties"] == 4
           and generate("separation-profile", 10, 5) == [0, 0, 0, 0, 0])
    def _closed(b, n):
        seen = set(scene(b, n)["digits"])
        gone = set(range(b)) - seen
        return all(b - 1 - d in seen for d in seen) and all(b - 1 - d in gone for d in gone)
    expect("with complementary halves, the digits that occur are closed under d -> (base - 1) - d, and so are the "
           "digits that never occur: for 1/7 the pairs are 1-8, 4-5, 2-7 that occur and 3-6, 0-9 that never do",
           all(_closed(b, n) for b, n in small if _half_turn(b, n))
           and a7["excluded"] == [0, 3, 6, 9] and {9 - d for d in (1, 4, 2)} == {8, 5, 7})
    expect("for 1/7 the digits that never occur are exactly the multiples of 3, and the complement of the block is a "
           "multiple of it: 6 x 142857 = 857142",
           a7["excluded"] == [d for d in range(10) if d % 3 == 0] and 6 * 142857 == 857142 == 999999 - 142857)
    expect("twin: neither is general. 1/13 never shows 1, 4, 5, 8, which are not the multiples of anything; and 3069, "
           "the never-shown digits of 1/7 written in the same order, has complement 6930, which is not a multiple of it",
           alignments(10, 13)["excluded"] == [1, 4, 5, 8] and 9999 - 3069 == 6930 and 6930 % 3069 != 0)
    expect("1/13 = 0.(076923) excludes 1, 4, 5, 8, the digits of 2/13 = 0.(153846) that it does not share",
           alignments(10, 13)["excluded"] == [1, 4, 5, 8])
    expect("primality: 2^61 - 1 is prime; 561, 2^67 - 1 and 3215031751 are not",
           is_prime(2 ** 61 - 1) and not is_prime(561) and not is_prime(2 ** 67 - 1)
           and not is_prime(3215031751))
    fs, left = factor_bounded(10 ** 32 - 10 ** 16 + 1)
    whole = left
    for q, e in fs.items():
        whole *= q ** e
    expect("a 32-digit cyclotomic value is handled without hanging, and what is reported multiplies back to it",
           whole == 10 ** 32 - 10 ** 16 + 1 and all(is_prime(q) for q in fs))
    expect("twin: a product of two primes above the trial limit is returned as an unfactored composite",
           factor_bounded(1000003 * 1000033) == ({}, 1000003 * 1000033))
    expect("x^4 = b solvable by the power test agrees with trying every x, for b up to 12 and primes below 200",
           all(has_fourth_root(b, q) == any(pow(x, 4, q) == b % q for x in range(1, q))
               for b in range(2, 13) for q in range(3, 200) if is_prime(q) and b % q))
    found = {b: diverge("half-turn", "no-fourth-root", b, 120) for b in (5, 6, 7, 12)}
    expect("'even order' and 'no fourth root' part at term 54 (449) in base 5, 16 (97) in base 6, "
           "18 (113) in base 7, 28 (193) in base 12",
           [(found[b]["first_difference"], found[b]["a"]) for b in (5, 6, 7, 12)]
           == [(54, 449), (16, 97), (18, 113), (28, 193)])
    expect("and at each of those primes the order is even while a fourth root exists",
           all(order(b, q) % 2 == 0 and has_fourth_root(b, q) for b, q in ((5, 449), (6, 97), (7, 113), (12, 193))))
    expect("twin: a rule compared with itself never differs",
           diverge("half-turn", "half-turn", 10, 60)["first_difference"] is None)
    expect("twin: a base that is a square has no full-period primes, and the rule says so by returning none",
           generate("full-period", 4, 5) == [] and generate("full-period", 10, 3) == [7, 17, 19])
    cat2 = [("A900010", "," + ",".join(str(x) for x in range(3, 60, 2)) + ","),
            ("A900011", ",3,5,7,9,11,13,15,17,19,21,23,99,"),
            ("A900012", ",1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,")]
    ours = [1] + list(range(3, 60, 2))
    hits = {h["a"]: h for h in confront(ours, cat2, probe=8) if h["skip"] == 1 and h["at"] == 0}
    expect("a sequence that starts one term later than ours is still found, and agrees throughout",
           hits["A900010"]["skip"] == 1 and hits["A900010"]["differs_at"] is None
           and hits["A900010"]["agree"] == 29)
    expect("twin: one that shares eleven terms and then differs is reported as different, with where",
           hits["A900011"]["differs_at"] == 12 and hits["A900011"]["agree"] == 11)
    expect("the verdict on those is AGREES, because one agrees on twenty terms or more",
           verdict(list(hits.values())) == "AGREES")
    expect("twin: with only the differing one in the catalogue the verdict is ABSENT, and the look-alike is kept "
           "with where it parts and what it had there",
           verdict(confront(ours, cat2[1:2], probe=8)) == "ABSENT"
           and confront(ours, cat2[1:2], probe=8)[0]["theirs_at"] == 99)
    short = [("A900020", "," + ",".join(str(3 * i + 1) for i in range(14)) + ",")]
    mine = [3 * i + 1 for i in range(80)]
    drifts = {"A900020": [3 * i + 1 for i in range(40)] + [0] * 40}
    holds = {"A900020": [3 * i + 1 for i in range(80)]}
    expect("a catalogued sequence that lists only fourteen terms, all matching, decides nothing: UNDECIDED",
           verdict(confront(mine, short), terms=mine) == "UNDECIDED" and confront(mine, short)[0]["agree"] == 14)
    expect("laid against its long list it is decided: AGREES on all 80 when the long list holds",
           verdict(confront(mine, short, extend=holds.get), terms=mine) == "AGREES"
           and confront(mine, short, extend=holds.get)[0]["source"] == "long")
    expect("twin: and ABSENT when the long list parts at term 41, which fourteen listed terms could never show",
           verdict(confront(mine, short, extend=drifts.get), terms=mine) == "ABSENT"
           and confront(mine, short, extend=drifts.get)[0]["differs_at"] == 40)
    listed_run = [4, 7, 11, 16]
    trial = listed_run + [22, 29]
    alternative = listed_run + [22, 30]
    repeated = confront(listed_run, [("A000000", ",4,7,99,4,7,11,16,")], probe=2, skips=(0,))
    expect("one catalogue entry has a disagreement at its first probe and a complete match at its second",
           [(h["at"], h["agree"], h["differs_at"]) for h in repeated] == [(3, 4, None), (0, 2, 2)]
           and verdict(repeated, terms=listed_run) == "UNDECIDED")
    def extended_hit(long_list):
        return confront(trial, [("A000000", ",4,7,11,16,")], probe=2, skips=(0,),
                        extend=lambda _: long_list)[0]
    expect("a shared probe cannot replace the listed row",
           extended_hit([4, 7, 99] + trial)["agree"] == 6
           and extended_hit([4, 7, 99, 22, 29])["source"] == "listed")
    for gap in ("?", ""):
        broken = [("A000000", f",4,7,{gap},11,16,")]
        for call in (lambda: confront(trial, broken, probe=2),
                     lambda: build_index(broken, probe=2, bits=4)):
            try:
                call()
            except ValueError as exc:
                expect("a missing listed term cannot silently join 7 to 11", "A000000" in str(exc))
            else:
                expect("a missing listed term was used as an adjacency", False)
    expect("each complete placement agrees at 22; neither order establishes the next term",
           all(extended_hit(sequence)["agree"] == 5 and extended_hit(sequence)["differs_at"] is None
               for sequence in (trial + alternative, alternative + trial)))
    tail = [("A900021", "," + ",".join(["7", "7", "9", "2", "8", "8", "1", "5"] + [str(3 * i + 1) for i in range(14)]) + ",")]
    expect("our opening run found only at the tail of a catalogued sequence's terms, after eight terms ours has no "
           "counterpart for, is not that sequence from its start: ABSENT, not UNDECIDED",
           confront(mine, tail)[0]["at"] == 8 and confront(mine, tail)[0]["differs_at"] is None
           and verdict(confront(mine, tail), terms=mine) == "ABSENT")
    expect("twin: the same fourteen terms at the start of a catalogued sequence leave it UNDECIDED, as above",
           confront(mine, short)[0]["at"] == 0 and verdict(confront(mine, short), terms=mine) == "UNDECIDED")
    # At a lower agreement threshold the same late start can now count.
    # Consult its available continuation before reporting an agreement.
    listed_tail = list(map(int, tail[0][1].strip(",").split(",")))
    for next_term, expected in ((mine[14], "AGREES"), (99, "ABSENT")):
        hits = confront(mine, tail, skips=(0,), extend=lambda _: listed_tail + [next_term], enough=14)
        expect(f"the fifteenth term {next_term} settles the fourteen-term tail",
               hits[0]["source"] == "long" and verdict(hits, 14, mine) == expected)
    prefix = [80, 81, 82, 83]
    twenty = [("A900021", "," + ",".join(map(str, prefix + mine[:20])) + ",")]
    hits = confront(mine, twenty, skips=(0,), extend=lambda _: prefix + mine[:30], enough=30)
    expect("twenty listed terms can still lead to thirty verified terms at a late start",
           hits[0]["agree"] == 30 and verdict(hits, 30, mine) == "AGREES")
    ones_twos = [1, 1, 2, 1, 1, 1, 2, 1, 1, 2] * 15
    primes_150 = _take(10, 150, lambda q: True)
    expect("weighing agreement by what it says: twenty of our terms that are all 1s and 2s say fewer than 40 bits; "
           "twenty distinct primes say far more",
           says_little(ones_twos, 0, 20) and not says_little(primes_150, 0, 20))
    plain_cat = [("A900030", "," + ",".join(map(str, ones_twos[:40])) + ",")]
    expect("so a catalogued sequence matching forty 1s and 2s is not called AGREES: it is UNDECIDED",
           confront(ones_twos, plain_cat)[0]["agree"] == 40
           and verdict(confront(ones_twos, plain_cat), terms=ones_twos) == "UNDECIDED")
    rule_x = primes_150
    rule_y = primes_150[:60] + [q + 2 for q in primes_150[60:]]                # parts from rule_x at term 61
    listed = [("A900040", "," + ",".join(map(str, primes_150[:45])) + ",")]    # lists 45 terms: before they part
    per = {"x": (rule_x, confront(rule_x, listed)), "y": (rule_y, confront(rule_y, listed))}
    mark_ties(per)
    expect("one catalogued sequence matching two rules that part beyond its listed terms is TIED for both, "
           "with the term at which they part",
           verdict(per["x"][1], terms=rule_x) == "TIED" == verdict(per["y"][1], terms=rule_y)
           and per["x"][1][0]["tied"] == [("y", 61)])
    longer = {"A900040": primes_150[:120]}
    per2 = {"x": (rule_x, confront(rule_x, listed, extend=longer.get)),
            "y": (rule_y, confront(rule_y, listed, extend=longer.get))}
    mark_ties(per2)
    expect("twin: with its long list the tie is gone: it AGREES with one rule and is ABSENT for the other, "
           "which it leaves at term 61",
           verdict(per2["x"][1], terms=rule_x) == "AGREES" and verdict(per2["y"][1], terms=rule_y) == "ABSENT"
           and per2["y"][1][0]["differs_at"] == 60)
    same_list = {"x": (rule_x, confront(rule_x, listed)), "z": (list(rule_x), confront(rule_x, listed))}
    mark_ties(same_list)
    expect("twin: two rules that give the same list are not a tie: both AGREE",
           verdict(same_list["x"][1], terms=rule_x) == "AGREES" == verdict(same_list["z"][1], terms=rule_x))
    asked = []

    def watched(anum):
        asked.append(anum)
        return longer.get(anum)
    deep_cat = [("A900041", "," + ",".join(["4", "6", "8", "9", "10", "12"] + [str(q) for q in primes_150[:12]]) + ","),
                ("A900042", "," + ",".join(str(q if i < 14 else q + 1) for i, q in enumerate(primes_150[:30])) + ",")]
    confront(rule_x, listed + deep_cat, extend=watched)
    expect("the long list is asked for only where the listed terms ran out while still matching and lined up: "
           "once, for the one candidate at that null, and not for a tail match or for one that already differs",
           asked == ["A900040"])
    run_a, run_b = primes_150[:17], primes_150[17:40]
    expect("fingerprints compose: F(a + b) = turn(F(a), 7 x len(b)) XOR F(b), at every split of forty primes",
           all(fingerprint(primes_150[:40]) == _turn(fingerprint(primes_150[:c]), 7 * (40 - c)) ^ fingerprint(primes_150[c:40])
               for c in range(41)) and fingerprint(run_a + run_b) != fingerprint(run_b + run_a))
    cat3 = listed + deep_cat + [("A900043", "," + ",".join(map(str, primes_150[30:70])) + ","),
                                ("A900044", "," + ",".join(map(str, primes_150[2:20])) + ",")]
    idx = build_index(cat3, bits=8)
    by_scan = sorted((r, s) for r, (_, row) in enumerate(cat3) for s in range(4)
                     if [int(x) for x in row.strip(",").split(",")][s:s + 10] == rule_x[:10])
    expect("the two-pass index returns exactly the windows a plain scan of every start finds, for a run it holds; "
           "and for a run only deep inside a row, which it does not index, nothing",
           sorted(index_lookup(idx, cat3, rule_x[:10])) == by_scan == [(0, 0), (2, 0)]
           and index_lookup(idx, cat3, primes_150[8:18]) == []
           and sum(idx["offsets"][-1:]) == len(idx["entries"]))
    seen = where(rule_x, cat3, idx)
    expect("looking up every position of ours finds the catalogued sequence that begins at our 31st term, "
           "which the first four positions could never show; the rolling fingerprint equals the direct one",
           {"a": "A900043", "ours_from": 31, "theirs_from": 1, "agree": 40} in seen
           and any(h["a"] == "A900040" and h["ours_from"] == 1 for h in seen)
           and all(h["a"] != "A900044" for h in seen))

    # fold-form pass, container-bound run, reverse-walk verification, and flat-file mmap index
    sample_bytes = bytes((i * 73 + 19) & 0xFF for i in range(512))
    juncs, facc = fold_form_pass(sample_bytes)
    run_ff = fold_form_run(sample_bytes)
    expect("fold-form pass lands every junction in the [7,4,3] null space, verifies by reverse walk, "
           "and shrinks recursively until container-bound termination",
           len(juncs) > 0
           and all(_SYN7[acc & 0x7F] == 0 for _, acc in juncs)
           and fold_form_reverse_verify(sample_bytes, juncs, facc)
           and run_ff["depth"] >= 2
           and run_ff["passes"][-1][1] * 2 < len(sample_bytes))
    flipped = bytearray(sample_bytes)
    flipped[100] ^= 0x01
    skipped = (
        [(juncs[0][0] + juncs[1][0], juncs[1][1])] + juncs[2:]
        if len(juncs) >= 2 else []
    )
    expect("twin: flipping one byte, altering the final state, or skipping a junction breaks reverse-walk verification",
           not fold_form_reverse_verify(flipped, juncs, facc)
           and not fold_form_reverse_verify(sample_bytes, juncs, facc ^ 1)
           and (len(juncs) < 2 or not fold_form_reverse_verify(sample_bytes, skipped, facc)))

    import io
    import tempfile
    from http.client import IncompleteRead
    from unittest.mock import patch
    with tempfile.TemporaryDirectory() as cache, patch("urllib.request.urlopen") as fetch, patch("time.sleep") as wait:
        fetch.side_effect = [OSError("offline"), IncompleteRead(b"0 8", 12),
                             io.BytesIO(b"# no terms\n"), io.BytesIO(b"0 8\n1 13\n2 21\n")]
        attempts = [fetched_terms("A000000", cache) for _ in range(5)]
        expect("an unavailable or interrupted b-file can be retried; a usable list is reused",
               attempts == [None, None, None, [8, 13, 21], [8, 13, 21]]
               and fetch.call_count == wait.call_count == 4)
        bfile = os.path.join(cache, "b000000.txt")
        for indices in ((-2, -1, 0), (-2, 0, 1), (0, 0, 1), (2, 1, 0), ("x", "y", "z")):
            with open(bfile, "w") as stream:
                for index, value in zip(indices, (8, 13, 21)):
                    print(index, value, "# local fixture", file=stream)
            expected = [8, 13, 21] if indices == (-2, -1, 0) else []
            expect(f"b-file term positions {indices} retain their adjacency", _read_bfile(bfile) == expected)
    with tempfile.TemporaryDirectory() as tmpdir:
        idx_big = build_index(cat3, bits=12)
        idx_path = os.path.join(tmpdir, "test.pidx")
        meta = write_index(idx_big, idx_path)
        with open_index(idx_path, catalogue=cat3) as flat:
            flat_hits = sorted(index_lookup(flat, cat3, rule_x[:10]))
            flat_deep = index_lookup(flat, cat3, primes_150[8:18])
            flat_seen = where(rule_x, cat3, flat)
            flat_entries_off = flat.entries_off
            flat_offsets_off = flat.offsets_off
            flat_ok = (
                meta["file_size"] == os.path.getsize(idx_path) == flat.file_size
                and meta["pages"] >= 4
                and flat.fold_junctions >= 1
                and flat.num_sequences == len(cat3)
                and flat.num_entries == len(idx_big["entries"])
                and flat_hits == by_scan
                and flat_deep == []
                and flat_seen == seen
            )
        expect("the flat-file mmap index read in place matches the in-memory index on every lookup and where-scan, "
               "and passes fold-form reverse-walk verification across multiple pages", flat_ok)

        def _open_fails(p: str, catalogue=None) -> bool:
            try:
                with open_index(p, catalogue=catalogue):
                    return False
            except ValueError:
                return True

        with open(idx_path, "rb") as stream:
            raw_idx = bytearray(stream.read())
        legacy_path = os.path.join(tmpdir, "legacy.pidx")
        legacy = idx_big.copy()
        del legacy["catalogue_digest"]
        write_index(legacy, legacy_path)
        with open_index(legacy_path, catalogue=cat3) as flat:
            legacy_hits = sorted(index_lookup(flat, cat3, rule_x[:10]))
        swapped = cat3[::-1]
        expect("a valid index belongs to its catalogue: both formats accept the matching rows "
               "and reject the same rows in reverse order",
               legacy_hits == by_scan and _open_fails(idx_path, swapped) and _open_fails(legacy_path, swapped))
        bad_offset = os.path.join(tmpdir, "bad_offset.pidx")
        tampered_off = bytearray(raw_idx)
        tampered_off[flat_offsets_off + 4] ^= 0x01
        with open(bad_offset, "wb") as fh:
            fh.write(tampered_off)
        bad_entry = os.path.join(tmpdir, "bad_entry.pidx")
        tampered_ent = bytearray(raw_idx)
        tampered_ent[flat_entries_off] ^= 0x01
        with open(bad_entry, "wb") as fh:
            fh.write(tampered_ent)
        bad_magic = os.path.join(tmpdir, "bad_magic.pidx")
        tampered_magic = bytearray(raw_idx)
        tampered_magic[0:8] = b"PRISMBAD"
        with open(bad_magic, "wb") as fh:
            fh.write(tampered_magic)
        bad_trunc = os.path.join(tmpdir, "bad_trunc.pidx")
        with open(bad_trunc, "wb") as fh:
            fh.write(raw_idx[:-1])
        expect("twin: flipping one bit in offsets or entries, corrupting the magic, or truncating the file is refused on open",
               _open_fails(bad_offset) and _open_fails(bad_entry) and _open_fails(bad_magic) and _open_fails(bad_trunc))
    only_x, only_y = residual([3, 5, 11, 13, 17, 19, 29], [3, 5, 7, 11, 13, 19, 23, 31])
    expect("a decreasing sample can revisit a smaller term; its last value is no upper bound",
           _residual_comparison([0, 0, 1, 0], [3, 27, 1, 9]) == (None, [0, 0, 0], [3, 27, 9])
           and _residual_comparison([], [-2, 0]) == (None, [], []))
    expect("the residual of two lists is each side's terms the other lacks, up to where both reach: "
           "17 and 29 on one side, 7 and 23 on the other (31 lies beyond the first list)",
           (only_x, only_y) == ([17, 29], [7, 23]))
    ra, rb = residual(generate("half-turn", 2, 120), generate("no-fourth-root", 2, 120))
    expect("where 'half-turn' and 'no-fourth-root' part in base 2, what is left is a sequence: the primes for which "
           "the order of 2 is even although 2 has a fourth root, beginning 113, 257, 281; and nothing the other way",
           ra[:3] == [113, 257, 281] and rb == []
           and all(order(2, q) % 2 == 0 and has_fourth_root(2, q) for q in ra))
    expect("and it is one-sided in every base tried, as proved: a prime with no fourth root of the base always has "
           "even order; the reverse fails, and where it fails is the residual",
           all(residual(generate("half-turn", b, 80), generate("no-fourth-root", b, 80))[1] == [] for b in seven)
           and all(residual(generate("half-turn", b, 200), generate("no-fourth-root", b, 200))[0] for b in (2, 3, 5, 10)))
    expect("the period over coprime moduli only: in base 10 it begins 1, 6, 1, 2, 6, 16, 18 (n = 3, 7, 9, 11, 13, 17, 19)",
           generate("period-coprime", 10, 7) == [1, 6, 1, 2, 6, 16, 18])
    expect("a sample with only one value receives CONSTANT regardless of the catalogue",
           verdict(confront([0] * 50, cat2), terms=[0] * 50) == "CONSTANT"
           and verdict([], terms=[]) == "TOO_FEW_TERMS"
           and generate("excluded-digits", 2, 60) == [0] * 60)
    expect("twin: a run found nowhere is ABSENT", verdict(confront([2, 71, 828, 18, 28, 45, 90, 4, 5, 23], cat2)) == "ABSENT")

    def fails_loda(prog: str, count: int = 4, **kw) -> bool:
        try:
            run_loda(prog, count, **kw)
            return False
        except ValueError:
            return True

    fact_prog = "; factorial A000142\nmov $1,1\nlpb $0\n  mul $1,$0\n  sub $0,1\nlpe\nmov $0,$1"
    fib_prog = "#offset 0\nmov $2,1\nlpb $0\n  sub $0,1\n  add $1,$2\n  mov $3,$1\n  mov $1,$2\n  mov $2,$3\nlpe\nmov $0,$1"
    op_prog = (
        "mov $1,360 | dif $1,3 | dif $1,7 | dir $1,2 | lex $1,3 | "
        "add $1,5 | bin $1,2 | fac $1,2 | add $1,100 | nrt $1,2 | "
        "dgs $1,10 | dgr $1,10 | mov $2,16 | log $2,2 | add $0,$1 | add $0,$2"
    )
    indirect_prog = "mov $1,3 | mov $3,42 | mov $2,$$1 | add $0,$2 | trn $0,10"
    region_prog = "mov $1,2 | fil $1,3 | mov $2,3 | mov $3,4 | rol $1,3 | ror $1,2 | clr $1,1 | mov $0,$2"
    # Multi-cell lpb $0,2 descending (a, b): when b > 0 decrement b; else decrement a and set b=2 -> (a+1)*3 - 1 steps
    multi_lpb = "mov $1,2\nlpb $0,2\n  add $2,1\n  mov $3,$1\n  bin $3,1\n  equ $3,0\n  lpb $3\n    sub $0,1\n    mov $1,3\n    sub $3,1\n  lpe\n  sub $1,1\nlpe\nmov $0,$2"
    cat_loda = [("A000142", "," + ",".join(map(str, run_loda(fact_prog, 22))) + ",")]
    expect("LODA runs factorial (A000142), Fibonacci with lpe rollback (A000045), offsets, indirect cells, region ops, and multi-cell loops",
           run_loda(fact_prog, 8) == [1, 1, 2, 6, 24, 120, 720, 5040]
           and run_loda(fib_prog, 10) == [0, 1, 1, 2, 3, 5, 8, 13, 21, 34]
           and run_loda("#offset 1\nmul $0,$0", 5) == [1, 4, 9, 16, 25]
           and run_loda(op_prog, 1) == [13]
           and run_loda(indirect_prog, 3) == [32, 33, 34]
           and run_loda(region_prog, 1) == [3]
           and run_loda(multi_lpb, 4) == [2, 5, 8, 11]
           and verdict(confront(run_loda(fact_prog, 22), cat_loda), enough=20, terms=run_loda(fact_prog, 22)) == "AGREES")
    expect("LODA div/mod truncate toward zero like loda-cpp and dif does divide-if-exact",
           run_loda("mov $1,-7 | div $1,3 | mov $2,-7 | mod $2,3 | mov $3,12 | dif $3,3 | dif $3,5 | mul $1,100 | add $1,$2 | add $1,$3 | mov $0,$1", 1) == [-197])
    expect("LODA rollback twin: aborted lpe body does not keep partial side-effects",
           run_loda("mov $1,5 | lpb $0 | sub $0,1 | add $1,10 | lpe | mov $0,$1", 2) == [5, 15])
    expect("LODA syntax, div-by-zero, negative register, and step-budget runaway twins all fail with ValueError",
           fails_loda("lpe")
           and fails_loda("lpb $0\nadd $0,1")
           and fails_loda("div $0,0")
           and fails_loda("mov $-1,5")
           and fails_loda("mov $1,1000 | lpb $1 | sub $1,1 | lpe", 1, max_steps=50))
    seq_terms = {45: [0, 1, 1, 2, 3, 5], "A000040": [2, 3, 5, 7, 11]}
    expect("LODA seq opcode resolves dict (int or A-number) and callable lookups, and refuses missing or out-of-range lookups cleanly",
           run_loda("seq $0,45", 6, seq_lookup=seq_terms) == [0, 1, 1, 2, 3, 5]
           and run_loda("seq $0,40", 5, seq_lookup=seq_terms) == [2, 3, 5, 7, 11]
           and run_loda("seq $0,45", 4, seq_lookup=lambda sid, idx: seq_terms[sid][idx]) == [0, 1, 1, 2]
           and fails_loda("seq $0,45", 1)
           and fails_loda("seq $0,999999", 1, seq_lookup=seq_terms)
           and fails_loda("seq $0,45", 7, seq_lookup=seq_terms)
           and fails_loda("sub $0,1 | seq $0,45", 1, seq_lookup=seq_terms))
    print("PASS  every statement holds and every twin fails as it should." if not bad
          else "FAIL  see BROKEN above.")
    return 1 if bad else 0


# --------------------------------------------------------------------------- #
# command line
# --------------------------------------------------------------------------- #

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sc = sub.add_parser("scene", help="everything about 1/n in base b")
    sc.add_argument("base", type=int)
    sc.add_argument("modulus", type=int)
    ds = sub.add_parser("discrepancy", help="minimize nonzero places in a failed joint carry")
    ds.add_argument("base", type=int)
    ds.add_argument("width", type=int)
    ds.add_argument("--unsigned", action="store_true", help="use only ordinary nonnegative digits")
    ds.add_argument("--quiet", nargs="+", type=int, default=[], help="force zeros at positions numbered from 0")
    ds.add_argument("--active", nargs="+", type=int, default=[], help="force nonzero digits at these positions")
    sn = sub.add_parser("scan", help="generate each rule's sequence and look it up")
    sn.add_argument("--oeis", required=True, help="path to your copy of stripped.gz")
    sn.add_argument("--names", help="path to your copy of names.gz")
    sn.add_argument("--bases", default="2,3,5,6,7,10,12", help="comma-separated bases")
    sn.add_argument("--entries", help="path to your copy of the OEIS data repository (the folder holding "
                                      "seq/ and files/); candidates are then compared against their long term lists")
    sn.add_argument("--fetch", metavar="CACHE", help="a folder outside this repository; where a candidate's listed "
                    "terms run out while still matching, its long term list is fetched from oeis.org into it")
    sn.add_argument("--terms", type=int, default=None,
                    help="how many terms to generate (default 150 with --entries or --fetch, 45 without)")
    sn.add_argument("--probe", type=int, default=10, help="length of the run searched for")
    sn.add_argument("--enough", type=int, default=20, help="matching terms needed for AGREES")
    rs = sub.add_parser("residual", help="what is left where two rules part: each side's terms the other lacks")
    rs.add_argument("rule_a", choices=sorted(RULES))
    rs.add_argument("rule_b", choices=sorted(RULES))
    rs.add_argument("--base", type=int, default=10)
    rs.add_argument("--terms", type=int, default=400)
    rs.add_argument("--oeis", help="path to your copy of stripped.gz: each residual is then looked up")
    ix = sub.add_parser("index", help="build the content-addressed index and write it as one flat file read in place")
    ix.add_argument("--oeis", required=True, help="path to your copy of stripped.gz")
    ix.add_argument("--out", required=True, help="output path for the flat index file (outside this repository)")
    ix.add_argument("--probe", type=int, default=10, help="length of indexed windows")
    ix.add_argument("--starts", type=int, default=4, help="starting positions indexed per sequence")
    ix.add_argument("--bits", type=int, default=20, help="address width in bits (2^bits buckets)")
    wh = sub.add_parser("where", help="report matching catalogue placements beyond the first four rule positions")
    wh.add_argument("--oeis", required=True, help="path to your copy of stripped.gz")
    wh.add_argument("--index", help="optional flat index file: read in place via mmap if it exists, or written there if not")
    wh.add_argument("--bases", default="2,3,5,6,7,10,12")
    wh.add_argument("--terms", type=int, default=150)
    dv = sub.add_parser("diverge", help="where two rules first disagree, in one base")
    dv.add_argument("rule_a", choices=sorted(RULES))
    dv.add_argument("rule_b", choices=sorted(RULES))
    dv.add_argument("--base", type=int, default=10)
    dv.add_argument("--terms", type=int, default=400)
    ld = sub.add_parser("loda", help="evaluate a LODA assembly program (file path or inline code)")
    ld.add_argument("program", help="path to a .asm file, or inline LODA instructions")
    ld.add_argument("--terms", type=int, default=20, help="how many terms to generate")
    ld.add_argument("--offset", type=int, default=None, help="override #offset directive (default 0)")
    ld.add_argument("--max-steps", type=int, default=200_000, help="maximum LODA steps allowed per term")
    ld.add_argument("--oeis", help="optional path to stripped.gz to confront generated terms against")
    ld.add_argument("--names", help="optional path to names.gz")
    sub.add_parser("rules", help="list the rules")
    sub.add_parser("selftest", help="every statement with a case it fails on")
    a = ap.parse_args(argv)
    if a.cmd in ("scan", "where"):
        try:
            bases = [int(x) for x in a.bases.split(",")]
        except ValueError:
            ap.error("expected a comma-separated list of integer bases")
    else:
        bases = [getattr(a, "base", 2)]
    if min(bases) < 2 or (getattr(a, "terms", None) is not None and a.terms < 0):
        ap.error("need a radix of at least 2 and a nonnegative term count")
    if getattr(a, "probe", 1) < 1 or getattr(a, "starts", 1) < 1:
        ap.error("need a positive probe length and number of starts")
    if a.cmd == "index" and not 1 <= a.bits <= 28:
        ap.error("the flat index requires 1 to 28 address bits")
    try:
        catalogue = load_terms(a.oeis) if getattr(a, "oeis", None) is not None else None
    except (OSError, ValueError, EOFError) as exc:
        ap.error(str(exc))

    if a.cmd == "selftest":
        return selftest()
    if a.cmd == "discrepancy":
        try:
            row = discrepancy(a.base, a.width, signed=not a.unsigned, quiet=a.quiet, active=a.active)
        except ValueError as exc:
            ap.error(str(exc))
        print(f"Separate modulus {row['separate']}, joint modulus {row['modulus']}")
        if row["word"] is None:
            print("No discrepancy under these conditions.")
        else:
            print(f"Minimum nonzero places {row['minimum']}, minimizing words {row['count']}")
            print("One word", *row["word"])
        return 0
    if a.cmd == "rules":
        for name, (definition, _) in RULES.items():
            print(f"{name:<15} {definition}")
        return 0
    if a.cmd == "diverge":
        d = diverge(a.rule_a, a.rule_b, a.base, a.terms)
        if not d["compared"]:
            print(f"base {a.base}: no terms available for comparison between '{a.rule_a}' and '{a.rule_b}'.")
        elif d["first_difference"] is None:
            print(f"base {a.base}: '{a.rule_a}' and '{a.rule_b}' agree on all {d['compared']} terms compared. "
                  f"That is not a proof that they are the same.")
        else:
            print(f"base {a.base}: '{a.rule_a}' and '{a.rule_b}' agree for {d['first_difference'] - 1} terms "
                  f"and first differ at term {d['first_difference']}: {d['a']} against {d['b']}.")
        return 0
    if a.cmd == "index":
        idx = build_index(catalogue, probe=a.probe, starts=a.starts, bits=a.bits)
        meta = write_index(idx, a.out)
        print(f"wrote {meta['path']}: {meta['file_size']} bytes, {meta['num_entries']} windows of "
              f"{meta['num_sequences']} sequences ({meta['pages']} pages, {meta['fold_junctions']} fold junctions, "
              f"depth {meta['fold_depth']})")
        return 0
    if a.cmd == "where":
        flat: FlatIndex | None = None
        if a.index:
            if not os.path.isfile(a.index):
                built = build_index(catalogue)
                write_index(built, a.index)
            try:
                flat = open_index(a.index, verify=True, catalogue=catalogue)
            except ValueError as exc:
                print(exc)
                return 2
            index: dict | FlatIndex = flat
            print(f"index (mmap in place): {flat.num_entries} windows of {flat.num_sequences} sequences "
                  f"from {a.index} ({flat.file_size} bytes, fold-form verified)")
        else:
            index = build_index(catalogue)
            print(f"index: {len(index['entries'])} windows of {len(catalogue)} sequences, addressed by content")
        try:
            found = 0
            matched_entries = set()
            for rule in RULES:
                for b in bases:
                    terms = generate(rule, b, a.terms)
                    for h in where(terms, catalogue, index):
                        if h["ours_from"] > 4:              # the first four positions are the scan's own
                            found += 1
                            matched_entries.add(h["a"])
                            print(f"  {rule}, base {b}: rule term {h['ours_from']} and {h['a']} listed "
                                  f"term {h['theirs_from']} agree for all {h['agree']} terms compared")
            print(f"Matching placements beyond rule position 4    {found}")
            print(f"Distinct catalogue entries                    {len(matched_entries)}")
        finally:
            if flat is not None:
                flat.close()
        return 0
    if a.cmd == "residual":
        xs, ys = generate(a.rule_a, a.base, a.terms), generate(a.rule_b, a.base, a.terms)
        top, only_a, only_b = _residual_comparison(xs, ys)
        if not xs or not ys:
            print(f"No common range to compare. Generated {len(xs)} and {len(ys)} terms.")
            return 0
        scope = f"through {top} in the two sampled prefixes" if top is not None else "in the sampled prefixes"
        for name, other, left in ((a.rule_a, a.rule_b, only_a), (a.rule_b, a.rule_a, only_b)):
            print(f"base {a.base}: in '{name}' and not in '{other}', {len(left)} term(s) "
                  f"{scope}: {', '.join(map(str, left[:24]))}"
                  + (", ..." if len(left) > 24 else ""))
            if catalogue is not None and len(left) >= 10:
                hits = confront(left, catalogue)
                v = verdict(hits, terms=left)
                best = _examples_by_entry(h for h in hits if h["differs_at"] is None and h["agree"] >= 20)
                print(f"    looked up: {v}" + "".join(f"; {h['a']} agrees on all {h['agree']} terms compared" for h in best))
        return 0
    if a.cmd == "loda":
        src = a.program
        if os.path.isfile(src):
            with open(src, "rt", encoding="utf-8", errors="replace") as fh:
                src = fh.read()
        seq_lookup_fn = None
        if catalogue is not None:
            cat_rows = dict(catalogue)
            cat_cache: dict[int, list[int]] = {}

            def seq_lookup_fn(sid: int, idx: int) -> int:
                if sid not in cat_cache:
                    anum = f"A{sid:06d}"
                    raw_row = cat_rows.get(anum)
                    if raw_row is None:
                        raise ValueError(f"LODA seq {anum} not found in {a.oeis}")
                    cat_cache[sid] = _listed(anum, raw_row)
                vals = cat_cache[sid]
                if idx < 0 or idx >= len(vals):
                    raise ValueError(f"LODA seq A{sid:06d}[{idx}] out of range in {a.oeis} (have {len(vals)} terms)")
                return vals[idx]
        try:
            terms = run_loda(src, a.terms, offset=a.offset, max_steps=a.max_steps, seq_lookup=seq_lookup_fn)
        except ValueError as exc:
            print(exc)
            return 2
        off = _parse_loda(src)[0] if a.offset is None else a.offset
        print(f"LODA offset {off}, {len(terms)} term(s): {', '.join(map(str, terms))}")
        if catalogue is not None:
            if len(terms) < 10:
                print(f"verdict: skipped OEIS confrontation (need at least 10 terms; got {len(terms)})")
            else:
                names = load_names(a.names) if a.names else {}
                hits = confront(terms, catalogue)
                v = verdict(hits, terms=terms)
                print(f"verdict: {v}")
                for h in _examples_by_entry(h for h in hits if h["differs_at"] is None and h["agree"] >= 20):
                    print(f"  {h['a']} agrees on all {h['agree']} terms compared: {names.get(h['a'], '')[:66]}")
        return 0
    if a.cmd == "scene":
        try:
            print(show_scene(scene(a.base, a.modulus)))
        except ValueError as exc:
            print(exc)
            return 2
        return 0
    names = load_names(a.names) if a.names else {}
    cache: dict[str, list[int] | None] = {}

    def extend(anum: str):
        if anum not in cache:
            cache[anum] = (long_terms(a.entries, anum) if a.entries else None) \
                or (fetched_terms(anum, a.fetch) if a.fetch else None)
        return cache[anum]
    use_long = bool(a.entries or a.fetch)              # either source turns long-list comparison on
    hint = "" if use_long else "; pass --fetch or --entries to compare against long term lists"
    n_terms = (150 if use_long else 45) if a.terms is None else a.terms
    print(f"catalogue: {len(catalogue)} sequences from {a.oeis.rsplit('/', 1)[-1]}; "
          + ("a candidate still matching at the end of its listed terms can use an available longer list"
             + (" (OEIS download cache: " + a.fetch + ")" if a.fetch else "")
             if use_long else
             "no --fetch or --entries given, so each candidate is compared against its few dozen listed terms only"))
    print(f"terms generated per rule and base: up to {n_terms}; a verdict of AGREES needs {a.enough} matching terms")
    tally: dict[str, int] = {}
    absent: list[tuple[str, int, list[int]]] = []
    results: dict[tuple[str, int], tuple[list[int], list[dict]]] = {}
    for b in bases:                       # every rule in a base first, so that ties between rules can be seen
        per = {}
        for rule in RULES:
            terms = generate(rule, b, n_terms)
            # Skip the catalogue lookup when all generated terms agree.
            per[rule] = (terms, confront(terms, catalogue, a.probe, extend=extend if use_long else None, enough=a.enough)
                         if len(terms) >= a.probe and len(set(terms)) > 1 else [])
        mark_ties(per, a.enough)
        for rule in RULES:
            results[(rule, b)] = per[rule]
    for rule, (definition, _) in RULES.items():
        print(f"\n{rule}: {definition}")
        for b in bases:
            terms, hits = results[(rule, b)]
            v = verdict(hits, a.enough, terms) if len(terms) >= a.probe else "TOO_FEW_TERMS"
            tally[v] = tally.get(v, 0) + 1
            print(f"  base {b:>2}  {v:<12} {', '.join(map(str, terms[:14]))}, ...")
            same = [h for h in hits if h["differs_at"] is None]
            strong = [h for h in same if h["agree"] >= a.enough and not says_little(terms, h["skip"], h["agree"])]
            lined = [h for h in hits if h["at"] <= 3]
            tails = len(hits) - len(lined)
            near = max((h for h in lined if h["differs_at"] is not None), key=lambda h: h["agree"], default=None)
            if v == "CONSTANT":
                print(f"           all {len(terms)} generated terms equal {terms[0]}; catalogue lookup skipped")
            elif v == "AGREES":
                for h in _examples_by_entry(h for h in strong if not h.get("tied")):
                    print(f"           {h['a']} agrees on all {h['agree']} terms compared"
                          + f" (rule term {h['skip'] + 1}, catalogue term {h['at'] + 1})"
                          + (" against its long list" if h["source"] == "long" else " against its listed terms")
                          + f": {names.get(h['a'], '')[:66]}")
            elif v == "TIED":
                for h in _examples_by_entry(strong):
                    other, part = h["tied"][0]
                    print(f"           {h['a']} matches this rule on all {h['agree']} terms compared, and matches "
                          f"'{other}' at an admitted placement. The generated rules differ at term {part}{hint}"
                          + f": {names.get(h['a'], '')[:50]}")
            elif v == "UNDECIDED":
                cand = [h for h in same if h["at"] <= 3]
                best = cand[0]
                why = (f"fewer than {a.enough} terms" if best["agree"] < a.enough
                       else "the matching values repeat too often to identify the rule")
                print(f"           {len(cand)} matching placements in {len({h['a'] for h in cand})} sequence(s). "
                      f"Longest: {best['a']}, {best['agree']} terms from rule term {best['skip'] + 1} "
                      f"and catalogue term {best['at'] + 1}; {why}{hint}")
            elif v == "TOO_FEW_TERMS":
                print(f"           the rule gives {len(terms)} term(s) for this base below its search cap: "
                      f"nothing to look up")
            else:
                absent.append((rule, b, terms))
                if not hits:
                    print(f"           no catalogued sequence contains {a.probe} consecutive terms of it, "
                          f"starting from any of its first four")
                if near is not None:
                    print(f"           {len(lined)} placements near the start differ. "
                          f"The longest agreement is {near['agree']} terms: {near['a']}, "
                          f"where our term {near['differs_at'] + 1} is {terms[near['differs_at']]} and its is "
                          f"{near['theirs_at']}: {names.get(near['a'], '')[:50]}")
                if tails:
                    print(f"           {tails} placements start beyond the catalogue's first four terms.")
    print("\n" + ", ".join(f"{k} {v}" for k, v in sorted(tally.items())))
    if absent:
        first: dict[tuple, tuple[str, int]] = {}
        for rule, b, terms in absent:
            first.setdefault(tuple(terms), (rule, b))
        print(f"\nNOT IN THIS DUMP: {len(absent)} rule-and-base pairs, {len(first)} different lists of terms.")
        for rule, b, terms in absent:
            twin_rule, twin_base = first[tuple(terms)]
            if (twin_rule, twin_base) != (rule, b):
                print(f"  {rule}, base {b}: the same terms as {twin_rule}, base {twin_base}")
                continue
            print(f"  {rule}, base {b}: {RULES[rule][0]}")
            print(f"      {', '.join(map(str, terms[:30]))}")
    print("\nABSENT and UNDECIDED are statements about this copy of the catalogue and this search, nothing more.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
