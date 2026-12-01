#!/usr/bin/env python3
"""prism -- split a repeating expansion into the parts that make it, and ask
whether the integer sequences those parts generate are already catalogued.

Take a base b and a modulus n with no common factor. The expansion of 1/n in
base b repeats. `prism` computes, in exact integers:

  the period        how long the repeat is: the order of b modulo n
  the repetend      the repeating block, as an integer and as digits
  the spectrum      b^period - 1 split into its cyclotomic factors, one per
                    divisor d of the period, each factored into primes
  the complement    whether the second half of the block is the digit-wise
                    complement of the first, and why
  the orbit         the remainders b^i mod n the digits are read from

From those it generates integer sequences by declared rules (one rule, one
sequence, no fitting), and looks each one up in a local copy of the OEIS term
dump. It reports the A-numbers that contain the run of terms, or that no
sequence in that dump does.

    python3 prism.py scene 10 7
    python3 prism.py scan --oeis /path/to/stripped.gz [--names /path/to/names.gz]
    python3 prism.py diverge half-turn no-fourth-root --base 5
    python3 prism.py rules
    python3 prism.py selftest

Standard library only. The OEIS data is not included and must not be: it is
governed by the OEIS End-User License. Download stripped.gz and names.gz from
oeis.org yourself and pass their paths.

WHAT "NOT FOUND" MEANS. That no sequence in the dump you supplied contains the
run of terms searched for. It does not mean the sequence is new. The dump has
a date; a sequence can be present under a transformation this search does not
try; and an absent sequence may simply be of no interest. See README.
"""
from __future__ import annotations

import argparse
import gzip
import sys
from math import gcd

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
    assert num % den == 0
    return num // den


def digits(value: int, base: int, width: int) -> list[int]:
    out = []
    for _ in range(width):
        out.append(value % base)
        value //= base
    return out[::-1]


# --------------------------------------------------------------------------- #
# the scene of one expansion
# --------------------------------------------------------------------------- #

def scene(b: int, n: int) -> dict:
    """Everything this program says about 1/n in base b. Raises ValueError if
    b and n share a factor: then the expansion does not purely repeat."""
    m = order(b, n)
    if m == 0:
        raise ValueError(f"{b} and {n} share a factor: 1/{n} does not purely repeat in base {b}")
    whole = b ** m - 1
    rep = whole // n
    spectrum = [(d, cyclotomic(d, b)) for d in divisors(m)]
    product = 1
    for _, v in spectrum:
        product *= v
    half = m % 2 == 0 and pow(b, m // 2, n) == n - 1
    dg = digits(rep, b, m)
    return {
        "base": b, "modulus": n, "period": m,
        "repetend": rep, "digits": dg,
        "orbit": [pow(b, i, n) for i in range(m)],
        "spectrum": spectrum, "spectrum_product_is_whole": product == whole,
        "carries_modulus": [d for d, v in spectrum if gcd(v, n) > 1],
        "half_turn_is_complement": half,
        "halves_sum_to_all_top_digits": half and all(dg[i] + dg[i + m // 2] == b - 1 for i in range(m // 2)),
    }


def show_scene(s: dict) -> str:
    b, n, m = s["base"], s["modulus"], s["period"]
    L = [f"1/{n} in base {b}",
         f"  period      {m}   (the order of {b} modulo {n})",
         f"  repetend    {s['repetend']}   digits {' '.join(map(str, s['digits']))}",
         f"  orbit       {' '.join(map(str, s['orbit']))}   (remainders the digits are read from)",
         f"  spectrum    {b}^{m} - 1 = " + " * ".join(f"Phi_{d}" for d, _ in s["spectrum"])]
    for d, v in s["spectrum"]:
        fs, left = factor_bounded(v)
        f = " * ".join(f"{p}^{e}" if e > 1 else str(p) for p, e in sorted(fs.items())) or "1"
        if left > 1:
            f = (f + " * " if fs else "") + f"[{left}: composite, no factor below 200000]"
        elif any(q >= _PROVEN_BELOW for q in fs):
            f += "   (largest factor passed a strong test, not a proof)"
        mark = "   <- carries the modulus" if d in s["carries_modulus"] else ""
        L.append(f"              Phi_{d}({b}) = {v} = {f}{mark}")
    L.append(f"              product equals {b}^{m} - 1: {s['spectrum_product_is_whole']}")
    if s["half_turn_is_complement"]:
        L.append(f"  complement  {b}^{m // 2} = -1 (mod {n}): the second half of the block is the "
                 f"complement of the first; each pair of digits sums to {b - 1}: {s['halves_sum_to_all_top_digits']}")
    else:
        L.append(f"  complement  -1 is not a power of {b} modulo {n}: the block has no complementary halves")
    return "\n".join(L)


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


def _primes_coprime(b: int, count: int) -> list[int]:
    out, n = [], 2
    while len(out) < count:
        if b % n and all(n % p for p in range(2, int(n ** 0.5) + 1)):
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


RULES = {
    "period":       ("a(n) = order of b modulo n, or 0 when b and n share a factor, n = 1, 2, 3, ...",
                     lambda b, k: [0 if n == 1 else order(b, n) for n in range(1, k + 1)]),
    "cyclotomic":   ("a(d) = Phi_d(b), d = 1, 2, 3, ...",
                     lambda b, k: [cyclotomic(d, b) for d in range(1, k + 1)]),
    "full-period":  ("primes p whose expansion 1/p in base b has the longest possible period, p - 1",
                     lambda b, k: _take(b, k, lambda q: order(b, q) == q - 1)),
    "half-turn":    ("primes p for which -1 is a power of b modulo p (complementary halves)",
                     lambda b, k: _take(b, k, lambda q: q > 2 and order(b, q) % 2 == 0)),
    "odd-period":   ("primes p whose expansion 1/p in base b has odd period (no complementary halves)",
                     lambda b, k: _take(b, k, lambda q: order(b, q) % 2 == 1)),
    "no-fourth-root": ("odd primes p, not dividing b, for which x^4 = b has no solution modulo p",
                     lambda b, k: _take(b, k, lambda q: q > 2 and not has_fourth_root(b, q))),
    "fourth-root":  ("primes p, not dividing b, for which x^4 = b has a solution modulo p",
                     lambda b, k: _take(b, k, lambda q: has_fourth_root(b, q))),
    "carrier":      ("a(n) = number of divisors d of the period of 1/n whose Phi_d(b) shares a factor with n, n coprime to b",
                     lambda b, k: [len(scene(b, n)["carries_modulus"]) for n in _coprime_from(b, k)]),
}


def generate(rule: str, b: int, k: int) -> list[int]:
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


def load_terms(path: str) -> list[tuple[str, str]]:
    """[(A-number, ',t1,t2,...,')] from a stripped.gz the user supplies."""
    out = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("A"):
                a, _, rest = line.partition(" ")
                out.append((a, rest.strip()))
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


def confront(terms: list[int], catalogue: list[tuple[str, str]], probe: int = 10,
             skips: tuple[int, ...] = (0, 1, 2, 3)) -> list[dict]:
    """Every catalogued sequence that contains a run of `probe` of our terms,
    compared with ours term by term for as far as both go.

    A short run can sit inside a sequence that is different further on, and a
    sequence that is the same can start one or two terms later than ours. So
    the probe is tried from each of the first few positions, and each hit is
    then laid beside our terms: `agree` counts the terms that match from the
    start of the probe, `overlap` is how many could be compared, and
    `differs_at` is the index in OUR list of the first disagreement, or None.
    """
    out: dict[str, dict] = {}
    for skip in skips:
        run = terms[skip:skip + probe]
        if len(run) < probe:
            break
        needle = "," + ",".join(map(str, run)) + ","
        for a, row in catalogue:
            if a in out or needle not in row:
                continue
            theirs = [int(x) for x in row.strip(",").split(",") if x.lstrip("-").isdigit()]
            at = next(i for i in range(len(theirs) - probe + 1) if theirs[i:i + probe] == run)
            agree, differs = 0, None
            for j in range(min(len(terms) - skip, len(theirs) - at)):
                if terms[skip + j] != theirs[at + j]:
                    differs = skip + j
                    break
                agree += 1
            out[a] = {"a": a, "skip": skip, "agree": agree, "differs_at": differs,
                      "overlap": min(len(terms) - skip, len(theirs) - at)}
    return sorted(out.values(), key=lambda h: (h["differs_at"] is not None, -h["agree"]))


def verdict(hits: list[dict], enough: int = 20) -> str:
    """AGREES, AGREES_BRIEFLY, DIFFERENT, AMBIGUOUS or ABSENT.

    AGREES means every term that could be compared matched, twenty or more
    of them. It does not mean the two sequences are the same: two different
    definitions can agree for longer than a catalogue lists terms."""
    same = [h for h in hits if h["differs_at"] is None]
    if not hits:
        return "ABSENT"
    if len(same) > 12:
        return "AMBIGUOUS"
    if any(h["agree"] >= enough for h in same):
        return "AGREES"
    if same:
        return "AGREES_BRIEFLY"
    return "DIFFERENT"


# --------------------------------------------------------------------------- #
# self-test: each statement with a case it fails on
# --------------------------------------------------------------------------- #

def selftest() -> int:
    bad = False

    def expect(label: str, ok: bool) -> None:
        nonlocal bad
        bad = bad or not ok
        print(f"  {'ok     ' if ok else 'BROKEN '} {label}")

    s = scene(10, 7)
    expect("1/7 in base 10: period 6, repetend 142857", s["period"] == 6 and s["repetend"] == 142857)
    expect("its spectrum is 9, 11, 111, 91 and multiplies to 999999",
           [v for _, v in s["spectrum"]] == [9, 11, 111, 91] and s["spectrum_product_is_whole"])
    expect("only Phi_6 carries the 7", s["carries_modulus"] == [6])
    expect("its halves are complements: 142 + 857 = 999",
           s["half_turn_is_complement"] and s["halves_sum_to_all_top_digits"] and 142 + 857 == 999)
    t = scene(10, 3)
    expect("twin: 1/3 has period 1 and no complementary halves",
           t["period"] == 1 and not t["half_turn_is_complement"])
    u = scene(10, 37)
    expect("twin: 1/37 has odd period 3 (027) and no complementary halves",
           u["period"] == 3 and u["digits"] == [0, 2, 7] and not u["half_turn_is_complement"])
    try:
        scene(10, 6)
        expect("twin: a modulus sharing a factor with the base is refused", False)
    except ValueError:
        expect("twin: a modulus sharing a factor with the base is refused", True)
    expect("Phi_d(b) against the polynomials written out: Phi_4(b) = b^2 + 1, Phi_12(b) = b^4 - b^2 + 1",
           all(cyclotomic(4, b) == b * b + 1 and cyclotomic(12, b) == b ** 4 - b * b + 1 for b in range(2, 40)))
    expect("the product of Phi_d(b) over d dividing m is b^m - 1, for b up to 12 and m up to 24",
           all(_prod(cyclotomic(d, b) for d in divisors(m)) == b ** m - 1
               for b in range(2, 13) for m in range(1, 25)))
    expect("twin: leaving one divisor out breaks that product",
           _prod(cyclotomic(d, 10) for d in divisors(6) if d != 3) != 10 ** 6 - 1)
    expect("order agrees with direct powering for every base up to 12 and modulus up to 200",
           all(order(b, n) == 0 or (pow(b, order(b, n), n) == 1
               and all(pow(b, j, n) != 1 for j in range(1, order(b, n))))
               for b in range(2, 13) for n in range(2, 201)))
    cat = [("A900001", ",1,6,1,2,6,"), ("A900002", ",0,1,6,1,2,60,")]
    expect("lookup finds a run inside a row", lookup([6, 1, 2, 6], cat) == ["A900001"])
    expect("twin: a run that only shares a prefix with a longer number is not found",
           lookup([1, 2, 6], cat) == ["A900001"])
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
    hits = {h["a"]: h for h in confront(ours, cat2, probe=8)}
    expect("a sequence that starts one term later than ours is still found, and agrees throughout",
           hits["A900010"]["skip"] == 1 and hits["A900010"]["differs_at"] is None
           and hits["A900010"]["agree"] == 29)
    expect("twin: one that shares eleven terms and then differs is reported as different, with where",
           hits["A900011"]["differs_at"] == 12 and hits["A900011"]["agree"] == 11)
    expect("the verdict on those is AGREES, because one agrees on twenty terms or more",
           verdict(list(hits.values())) == "AGREES")
    expect("twin: with only the differing one in the catalogue the verdict is DIFFERENT",
           verdict(confront(ours, cat2[1:2], probe=8)) == "DIFFERENT")
    expect("twin: a run found nowhere is ABSENT", verdict(confront([2, 71, 828, 18, 28, 45, 90, 4, 5, 23], cat2)) == "ABSENT")
    print("PASS  every statement holds and every twin fails as it should." if not bad
          else "FAIL  see BROKEN above.")
    return 1 if bad else 0


def _prod(xs) -> int:
    out = 1
    for x in xs:
        out *= x
    return out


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
    sn = sub.add_parser("scan", help="generate each rule's sequence and look it up")
    sn.add_argument("--oeis", required=True, help="path to your copy of stripped.gz")
    sn.add_argument("--names", help="path to your copy of names.gz")
    sn.add_argument("--bases", default="2,3,5,6,7,10,12", help="comma-separated bases")
    sn.add_argument("--terms", type=int, default=45, help="how many terms to generate")
    sn.add_argument("--probe", type=int, default=10, help="length of the run searched for")
    dv = sub.add_parser("diverge", help="where two rules first disagree, in one base")
    dv.add_argument("rule_a", choices=sorted(RULES))
    dv.add_argument("rule_b", choices=sorted(RULES))
    dv.add_argument("--base", type=int, default=10)
    dv.add_argument("--terms", type=int, default=400)
    sub.add_parser("rules", help="list the rules")
    sub.add_parser("selftest", help="every statement with a case it fails on")
    a = ap.parse_args(argv)

    if a.cmd == "selftest":
        return selftest()
    if a.cmd == "rules":
        for name, (definition, _) in RULES.items():
            print(f"{name:<15} {definition}")
        return 0
    if a.cmd == "diverge":
        d = diverge(a.rule_a, a.rule_b, a.base, a.terms)
        if d["first_difference"] is None:
            print(f"base {a.base}: '{a.rule_a}' and '{a.rule_b}' agree on all {d['compared']} terms compared. "
                  f"That is not a proof that they are the same.")
        else:
            print(f"base {a.base}: '{a.rule_a}' and '{a.rule_b}' agree for {d['first_difference'] - 1} terms "
                  f"and first differ at term {d['first_difference']}: {d['a']} against {d['b']}.")
        return 0
    if a.cmd == "scene":
        try:
            print(show_scene(scene(a.base, a.modulus)))
        except ValueError as exc:
            print(exc)
            return 2
        return 0
    catalogue = load_terms(a.oeis)
    names = load_names(a.names) if a.names else {}
    print(f"catalogue: {len(catalogue)} sequences from {a.oeis.rsplit('/', 1)[-1]}")
    tally: dict[str, int] = {}
    for rule, (definition, _) in RULES.items():
        print(f"\n{rule}: {definition}")
        for b in [int(x) for x in a.bases.split(",")]:
            terms = generate(rule, b, a.terms)
            hits = confront(terms, catalogue, a.probe)
            v = verdict(hits) if len(terms) >= a.probe else "TOO_FEW_TERMS"
            tally[v] = tally.get(v, 0) + 1
            print(f"  base {b:>2}  {v:<12} {', '.join(map(str, terms[:14]))}, ...")
            if v in ("AGREES", "AGREES_BRIEFLY"):
                for h in [h for h in hits if h["differs_at"] is None][:3]:
                    print(f"           {h['a']} agrees on all {h['agree']} terms compared"
                          + (f" (from our term {h['skip'] + 1})" if h["skip"] else "")
                          + f": {names.get(h['a'], '')[:74]}")
            elif v == "DIFFERENT":
                h = hits[0]
                print(f"           nearest is {h['a']}, which agrees for {h['agree']} terms and then differs "
                      f"at our term {h['differs_at'] + 1}: {names.get(h['a'], '')[:60]}")
            elif v == "AMBIGUOUS":
                print(f"           {len(hits)} sequences contain this run and agree as far as they go: "
                      f"the terms are too plain to identify one")
            elif v == "TOO_FEW_TERMS":
                print(f"           the rule gives {len(terms)} term(s) for this base below its search cap: "
                      f"nothing to look up")
            else:
                print(f"           no sequence in this dump contains {a.probe} consecutive terms of it, "
                      f"starting from any of its first four")
    print("\n" + ", ".join(f"{k} {v}" for k, v in sorted(tally.items())))
    print("ABSENT and DIFFERENT are statements about this dump and this search, nothing more.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
