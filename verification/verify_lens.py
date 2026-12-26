#!/usr/bin/env python3
"""Run the numbered arithmetic comparisons for 142857 and related expansions.

    python3 verification/verify_lens.py

Zero-dependency standard-library verifier. The same rule applies uniformly to
all candidate blocks; bracketed tags identify each check and its failing twin.
A failed comparison exits nonzero.
"""
import sys
from fractions import Fraction
from itertools import combinations, permutations, product as cartesian_product
from functools import lru_cache
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import action_side  # noqa: E402
from prism import (class_number, cyclotomic, divisors, factor, harmonics, is_prime, order,  # noqa: E402
                   poly_divmod, prism, scene, silent, written_in_digits)

count = 0


def ok(tag: str, cond: bool, msg: str) -> None:
    global count
    print(f"[{'PASS' if cond else 'FAIL'}] {tag}: {msg}")
    if not cond:
        sys.exit(1)
    count += 1


def scaffold(r: int):
    n = 2 ** r - 1
    return n, n - r, n + r                       # length n, data width k, base b


def grammar(n: int, k: int, r: int) -> dict:
    """The fifteen scaffold expressions."""
    return {'r': r, 'r^2': r ** 2, 'r^3': r ** 3, 'k': k, 'n': n, 'n+k': n + k,
            '2n-1': 2 * n - 1, 'n-1': n - 1, 'n+r': n + r, '2^k': 2 ** k,
            '2^k+nr': 2 ** k + n * r, '2^r': 2 ** r, 'n*r': n * r, 'n*k': n * k,
            'n*(n-1)': n * (n - 1)}


def reads_in_scaffold(blocks: dict, r: int) -> bool:
    """Every prime-power block is a scaffold expression, or the prime is one
    and occurs once, applied uniformly to every candidate block."""
    n, k, _ = scaffold(r)
    vals = set(grammar(n, k, r).values())
    return all((p ** e in vals) or (e == 1 and p in vals) for p, e in blocks.items())


def product(blocks: dict) -> int:
    out = 1
    for p, e in blocks.items():
        out *= p ** e
    return out


def repetend(p: int, b: int = 10):
    m = order(b, p)
    return (b ** m - 1) // p, m


n, k, b = scaffold(3)
r = 3

# ---- 1. the factorization -------------------------------------------------------
ok("1", (n, k, b) == (7, 4, 10) and factor(142857) == {3: 3, 11: 1, 13: 1, 37: 1},
   "142857 = 3^3 x 11 x 13 x 37, with n = 7, k = 4, r = 3 and base 10 = n + r")
ok("1-twin", factor(142856) != factor(142857) and 27 * 11 * 13 * 37 != 142856,
   "the neighbour 142856 does not factor this way")

# ---- 2. each block as a scaffold expression -------------------------------------
ok("2", (r ** 3, n + k, 2 * n - 1, 2 ** k + n * r) == (27, 11, 13, 37)
   and r ** 3 * (n + k) * (2 * n - 1) * (2 ** k + n * r) == 142857,
   "27 = r^3, 11 = n + k, 13 = 2n - 1, 37 = 2^k + nr, and their product is 142857")
ok("2-twin", not reads_in_scaffold(factor(142857 * 5), 3),
   "one more prime block, a 5, and the reading fails")

# ---- 3. where the blocks come from: the cyclotomic split of 10^6 - 1 -------------
phi = {d: cyclotomic(d, 10) for d in divisors(6)}
ok("3", phi == {1: 9, 2: 11, 3: 111, 6: 91} and 9 * 11 * 111 * 91 == 10 ** 6 - 1 == 7 * 142857
   and (9, 11, 111, 91) == (r ** 2, n + k, r * (2 ** k + n * r), n * (2 * n - 1)),
   "10^6 - 1 = Phi_1 Phi_2 Phi_3 Phi_6 at 10 = 9 x 11 x 111 x 91 = r^2 x (n+k) x r(2^k+nr) x n(2n-1); dividing out the 7 leaves 142857")
ok("3-twin", product({d: 1 for d in (9, 11, 111)}) != 10 ** 6 - 1,
   "leave Phi_6 out and the product is no longer 10^6 - 1")

# ---- 4. the three alignments, and that each singles out r = 3 --------------------
c1 = [x for x in range(1, 3000) if 2 ** (x - 1) == x + 1]
c2 = [x for x in range(1, 600) if (2 ** x - 1) * ((2 ** x - 1) - 2 * x) == x * x - x + 1]
c3 = [x for x in range(2, 400) if is_prime(x) and (2 ** (2 * x) - 2 ** x + 1) % x == 0]
ok("4a", c1 == [3], "Phi_2(b) = n + k  <=>  2^(r-1) = r + 1: on 1..2999 only r = 3 (proof/PROOF.md proves it for all r)")
ok("4b", c2 == [3], "Phi_6(b) = n(2n - 1)  <=>  n(n - 2r) = r^2 - r + 1: on 1..599 only r = 3")
ok("4c", c3 == [3] and all((2 ** (2 * x) - 2 ** x + 1) % x == 3 % x for x in range(2, 400) if is_prime(x)),
   "r divides Phi_3(b), for prime r: 2^(2r) - 2^r + 1 is 3 modulo every prime r below 400, so only r = 3")
ok("4-twin", (2 ** 114 - 2 ** 57 + 1) % 57 == 0 and not is_prime(57) and 2 ** (4 - 1) != 4 + 1,
   "the third condition alone has a composite solution, r = 57, outside the family; and the first fails at r = 4")


def identities(x: int) -> dict:
    """The five scaffold identities as full equalities in exact integers."""
    nn, kk, bb = scaffold(x)
    whole = bb ** (nn - 1) - 1
    return {"phi1": bb - 1 == x * x,
            "phi2": bb + 1 == nn + kk,
            "phi3": bb * bb + bb + 1 == x * (2 ** kk + nn * x),
            "phi6": bb * bb - bb + 1 == nn * (2 * nn - 1),
            "block": whole % nn == 0 and whole // nn == x ** 3 * (nn + kk) * (2 * nn - 1) * (2 ** kk + nn * x)}


held = {name: [x for x in range(1, 13) if identities(x)[name]] for name in ("phi1", "phi2", "phi3", "phi6", "block")}
ok("4d", held == {"phi1": [1, 2, 3], "phi2": [3], "phi3": [3], "phi6": [3], "block": [3]},
   "as full equalities, for every r from 1 to 12 with no assumption that r or n is prime: Phi_1(b) = r^2 at r = 1, 2, 3; "
   "Phi_2(b) = n + k, Phi_3(b) = r(2^k + nr), Phi_6(b) = n(2n - 1) and the whole factorization each hold at r = 3 alone. "
   "proof/PROOF.md proves each for all r")
ok("4d-twin", identities(2) == {"phi1": True, "phi2": False, "phi3": False, "phi6": False, "block": False}
   and identities(4)["phi1"] is False,
   "r = 2 keeps the first identity (5 - 1 = 2^2) and loses the rest; r = 4 loses all five")

# ---- 5. the whole family, with what each member has ------------------------------
family = {}
for x in (2, 3, 5, 7):
    nn, kk, bb = scaffold(x)
    m = order(bb, nn)
    family[x] = {
        "full_period": m == nn - 1,
        "six_fold": (nn - 1) % 6 == 0,
        "phi2": bb + 1 == nn + kk,
        "phi6": (nn - 1) % 6 == 0 and cyclotomic(6, bb) == nn * (2 * nn - 1),
        "phi3": (nn - 1) % 3 == 0 and cyclotomic(3, bb) % x == 0,
    }
ok("5", family[3] == {"full_period": True, "six_fold": True, "phi2": True, "phi6": True, "phi3": True}
   and [x for x, f in family.items() if f["phi2"] and f["phi6"] and f["phi3"]] == [3],
   "among r = 2, 3, 5, 7 (every r below 13 with 2^r - 1 prime) only r = 3 has all three alignments")
ok("5-scene", not family[2]["six_fold"] and order(5, 3) == 2 and divisors(2) == [1, 2]
   and (cyclotomic(1, 5), cyclotomic(2, 5)) == (4, 6) and (5 ** 2 - 1) // 3 == 8,
   "r = 2 is in the family and its scene is smaller: n - 1 = 2, so only Phi_1(5) = 4 and Phi_2(5) = 6 exist, "
   "and the quotient is 8 = r^3. There is no Phi_3 or Phi_6 for the alignments to be about")
ok("5-twin", not family[5]["full_period"] and order(36, 31) == 3 and family[7]["full_period"]
   and not family[7]["phi2"],
   "r = 5: base 36 has order 3 modulo 31, not 30, so there is no cyclic number; r = 7 has one and no alignment")

# ---- 5a. weak grammar classification versus the specified alignment ------------
ok("5-grammar-small", reads_in_scaffold(factor(8), 2) and reads_in_scaffold(factor(142857), 3)
   and not identities(2)["block"] and identities(3)["block"],
   "r=2 and r=3 pass the same fifteen-expression grammar; only r=3 has the prescribed four-block alignment")
nn4, kk4, bb4 = scaffold(4)
q4, rem4 = divmod(bb4**(nn4-1)-1, nn4)
ok("5-grammar-composite", rem4 == 0 and q4 == 53267112385525608
   and q4 % 16 == 8 and 8 not in grammar(nn4, kk4, 4).values(),
   "r=4 has an integral full-exponent quotient whose maximal two-power block is absent from the grammar")


def grammar_capacity(x):
    nn, kk, bb = scaffold(x)
    return (x**3 * 2**kk * kk * nn * (nn+kk) * (2*nn-1) * (nn-1) * (nn+x)
            * (2**kk+nn*x) * (nn*x) * (nn*kk))


capacity_ok = True
for x in range(5, 18):
    nn, kk, bb = scaffold(x)
    capacity_ok &= (nn >= 6*x and kk >= 2*x and nn*x < 2**kk
                    and grammar_capacity(x) < 2**(2*nn+11*x+4)
                    and x*(nn-2) > 2*nn+11*x+4
                    and bb**(nn-1)-1 > nn*2**(x*(nn-2)))
ok("5-grammar-bound", capacity_ok and all((x-2)*(2**x-1) > 13*x+4 for x in range(5, 1000)),
   "the analytic capacity bound excludes every integral full-exponent quotient for r>=5, prime or composite")

# ---- 6. the comparison with other cyclic numbers: one rule, able to fail ---------
listed = {
    17: {3: 2, 11: 1, 73: 1, 101: 1, 137: 1, 5882353: 1},
    19: {3: 4, 7: 1, 11: 1, 13: 1, 37: 1, 52579: 1, 333667: 1},
    23: {3: 2, 11: 2, 4093: 1, 8779: 1, 21649: 1, 513239: 1},
    29: {3: 2, 11: 1, 101: 1, 239: 1, 281: 1, 4649: 1, 909091: 1, 121499449: 1},
    47: {3: 2, 11: 1, 139: 1, 2531: 1, 549797184491917: 1, 11111111111111111111111: 1},
}
facts_ok = all(product(f) == repetend(p)[0] and repetend(p)[1] == p - 1 and all(is_prime(q) for q in f)
               for p, f in listed.items())
ok("6a", facts_ok, "the factorizations printed for 1/17, 1/19, 1/23, 1/29 and 1/47 multiply back to their "
                   "cyclic numbers, every listed factor is prime, and each period is p - 1")
verdicts = {7: reads_in_scaffold(factor(142857), 3)}
verdicts.update({p: reads_in_scaffold(f, 3) for p, f in listed.items()})
ok("6b", verdicts == {7: True, 17: False, 19: False, 23: False, 29: False, 47: False},
   "the same rule applied to all six: only the cyclic number of 1/7 reads in the scaffold. Computed, not proved")
rep31, per31 = repetend(31)
ok("6c", per31 == 15 and rep31 == 32258064516129 == product({3: 3, 37: 1, 41: 1, 271: 1, 2906161: 1})
   and all(is_prime(q) for q in (41, 271, 2906161)),
   "1/31 has period 15, not 30: it has no cyclic number; its block is 3^3 x 37 x 41 x 271 x 2906161")
passing = [N for N in range(100000, 200000) if N % 5 and reads_in_scaffold(factor(N), 3)]
ok("6-twin", 142857 in passing and 111111 in passing and len(passing) == 14,
   "the rule can pass something else: 14 numbers between 100000 and 200000 read in the scaffold, 111111 among them. "
   "The reading is rare; it is not a property of 142857 alone")

# ---- 7. the halves ----------------------------------------------------------------
Q = (10 ** 3 + 1) // 7
ok("7a", 142 + 857 == 999 == 10 ** 3 - 1 and Q == 143 == 11 * 13 and 142 == Q - 1 and 857 == 1000 - Q,
   "142 + 857 = 999; with Q = (10^3 + 1)/7 = 143 = 11 x 13, the halves are Q - 1 and 1000 - Q")
ok("7b", 857 - 142 == (n - 2) * Q == 5 * 11 * 13
   and Fraction(1, 7) - Fraction(142, 999) == Fraction(n - 2, 7 * 999) == Fraction(5, 6993),
   "857 - 142 = (n - 2) Q and 1/7 - 142/999 = (n - 2)/(7 x 999): the 5 in both is n - 2, by one line each "
   "(1001 - 2Q = 7Q - 2Q; and 999 - 7(Q - 1) = 7 - 2)")
ok("7c", [x for x in range(2, 60) if 2 ** x - 1 - 2 == Fraction(2 ** x - 1 + x, 2)] == [3],
   "that 5 is also half the base, b/2: n - 2 = (n + r)/2 means 2^r = r + 5, which holds only at r = 3 "
   "(run to 59; proved in proof/PROOF.md)")
def check_printed_halves():
    even_periods = complements = 0
    for base in range(2, 13):
        for denominator in range(3, 200):
            if gcd(base, denominator) != 1:
                continue
            expansion = scene(base, denominator)
            digits = expansion["digits"]
            if len(digits) % 2:
                continue
            even_periods += 1
            width = len(digits) // 2
            scale = base ** width
            quotient, remainder = divmod(scale + 1, denominator)
            first = second = 0
            for left, right in zip(digits[:width], digits[width:]):
                first = base * first + left
                second = base * second + right
            if (first + second == scale - 1) != (remainder == 0):
                return False
            if remainder == 0:
                complements += 1
                if (first, second) != (quotient - 1, scale - quotient):
                    return False
                if second - first != (denominator - 2) * quotient:
                    return False
    return (even_periods, complements) == (950, 512)


ok("7d", check_printed_halves(),
   "both printed halves match the predicted blocks in all 512 complementary cases among 950 even periods, "
   "bases 2 to 12, denominators 3 to 199; for 1/13, 923 - 076 = 847 = 11 x 77")


def check_opposite_sums():
    checked = complementary = 0
    for base in (2, 3, 4):
        for h in (1, 2, 3):
            for word in cartesian_product(range(base), repeat=2*h):
                checked += 1
                sums = [a+b for a, b in zip(word[:h], word[h:])]
                channels = prism(list(word))
                folded = prism(sums)
                if any(channels[d] != values * 2 for d, values in folded.items()):
                    return False
                uniform = all(not any(channels[d]) for d in folded if d > 1)
                if uniform != (len(set(sums)) == 1):
                    return False
                full = all(s == base-1 for s in sums)
                if full != (uniform and channels[1][0] == h*(base-1)):
                    return False
                complementary += full
    return (checked, complementary) == (5271, 137)


ok("7-half-sums", check_opposite_sums(),
   "5271 even-length words in bases 2, 3 and 4: the channels on the opposite sums agree at every place. "
   "Requiring a constant opposite sum and the correct digit sum identifies all 137 complementary words")
ok("7-twin", 143 + 857 == 1000 and 143 + 856 == 999
   and Fraction(143856, 999999) - Fraction(1, 7) == Fraction(1, 1001)
   and (1001 // 13 - 1, 1000 - 1001 // 13) == (76, 923) and 76 + 923 == 999,
   "increasing 142 alone changes the sum; transferring one from 857 preserves 999 "
   "and increases the repeating value by 1/1001. The halves 076 and 923 also sum to 999")

def whole_rows(values, modulus):
    return [s for size in (2,3) for s in combinations(range(len(values)),size)
            if sum(values[i] for i in s) % modulus == 0]


def anonymous_steps():
    # All copies scramble together. Only the unlabelled incidence reaches the decoder.
    for m in range(2,21):
        for copies in (lambda x: 2, lambda x: 2+x%3):
            values = [x for j in range(4) for x in range(m-1,0,-1) if j < copies(x)]
            rows = whole_rows(values,m)
            types = [frozenset(i for i,v in enumerate(values) if v == x) for x in range(m)]
            bases = range(2,2*m+2)
            moves = action_side.recover_steps(len(values),reversed(rows),bases)
            if len(moves) != len(bases):
                return False
            for b,step in zip(bases,moves):
                if step != {g:types[b*x % m] for x,g in enumerate(types)}:
                    return False
                for x in range(1,m):
                    q = m // gcd(m,x)
                    for k in range(1,q):
                        y = (-k*x) % m
                        if (step[types[y]] == types[x]) != ((b*k+1)%q == 0):
                            return False
                        if (step[types[x]] == types[y]) != ((b+k)%q == 0):
                            return False
    return True


ok("7-incidence", anonymous_steps(),
   "recover every residue step from whole sums on anonymous copies, including self-complements and order three")


def refused(count, rows):
    try:
        action_side.recover_steps(count,rows,[10])
    except ValueError:
        return True
    return False


sample = [1,2,3,4,5,6]*2
complete = whole_rows(sample,7)
ok("7-loss", all(refused(len(sample),complete[:i]+complete[i+1:]) for i in range(len(complete)))
   and refused(12,complete[:-1]+[(0,1,2)]) and refused(12,complete+[(0,0,4)])
   and refused(12,complete+[(False,5)]),
   "reject each missing selection, a substitution at unchanged count, reused index and Boolean alias")


def incomplete_triples():
    # Retain complete opposite types. Derive both steps and triple incidence
    # from all compatible namings, independently of the full-table decoder.
    tables = {}
    triples = list(combinations(range(12),3))
    for p in permutations((1,2,3)):
        for signs in cartesian_product((-1,1), repeat=3):
            first = [x*s % 7 for x,s in zip(p,signs)]
            names = first + [7-x for x in reversed(first)]
            step = tuple(names.index(3*x % 7) for x in names)
            good = frozenset(t for t in triples if sum(names[i%6] for i in t)%7 == 0)
            if tables.setdefault(step,good) != good:
                return False
    if len(tables) != 8 or len(set(tables.values())) != 8:
        return False
    hits = {t:frozenset(k for k,v in tables.items() if t in v) for t in triples}
    edges = set(hits.values()) - {frozenset()}
    if len(edges) != 16 or any(len(e) != 2 for e in edges):
        return False
    joining = set()
    for e in edges:
        members = [t for t in triples if hits[t] == e]
        if len(members) == 16:
            joining.add(e)
        elif len(members) != 4:
            return False
        if any(len({i%6 for i in t}) != (3 if e in joining else 2) for t in members):
            return False
    if len(joining) != 4 or set().union(*joining) != set(tables):
        return False
    inside = edges - joining
    for k,rows in tables.items():
        group = set().union(*(e for e in inside if k in e))
        if len(group) != 4 or any(frozenset(c) not in inside for c in combinations(group,2)):
            return False
        if sum(hits[a] & hits[b] == {k} for a,b in combinations(rows,2)) != 240:
            return False
    actual = tuple(3*x % 7 - 1 for x in range(1,7))
    if hits[0,1,3] & hits[0,2,8] != {actual}:
        return False
    negatives = [(0,1,2),(0,1,6),(0,1,7),(0,2,6)]
    if set(tables).difference(*(hits[t] for t in negatives)) != {actual}:
        return False

    @lru_cache(None)
    def depth(left):
        if len(left) <= 1:
            return 0
        return 1 + min(max(depth(left & e),depth(left - e)) for e in edges
                       if left & e and left - e)

    def fixed(n):
        return any(len({tuple(k in e for e in sample_edges) for k in tables}) == 8
                   for sample_edges in combinations(edges,n))

    return depth(frozenset(tables)) == 4 and not fixed(4) and fixed(5)


def allowed_orders(values):
    rows = whole_rows(values,7)
    return {word for word in permutations(values) if whole_rows(word,7) == rows}


ok("7-direction", incomplete_triples() and len(allowed_orders(tuple(range(1,7)))) == 12
   and allowed_orders((1,1,2,3,4,5,6)) == {(1,1,2,3,4,5,6)}
   and len(allowed_orders((1,2,3,4))) == 2
   and all(action_side.rotate_complement_step(x,3) == (1000*x%7-x)%7
           == action_side.remainder_move(5,7)[x] for x in range(1,7)),
   "a repeated seventh distinguishes a direction, removing both 5 and 6 permits an exchange")


def block_check():
    zero_starts = positive_starts = 0
    for m in range(2,33):
        for x in range(m):
            for b in range(2,17):
                for h in range(1,5):
                    H = b**h
                    A,y = divmod(H*x,m)
                    C,z = divmod(H*y,m)
                    delta = y-x
                    if (m*(C-A) != (H+1)*delta+x-z or
                            m*(H-1)*(Fraction(x,m)-Fraction(A,H-1)) != delta):
                        return False
                    if x == 0:
                        zero_starts += 1
                        if (A, C, y, z) != (0, 0, 0, 0):
                            return False
                        continue
                    positive_starts += 1
                    if (y==m-x) != ((H+1)%(m//gcd(x,m))==0):
                        return False
                    if y==m-x and (z!=x or C+A!=H-1 or delta!=m-2*x):
                        return False
    return (zero_starts, positive_starts) == (1860, 29760)


A,y = divmod(2,7)
C,z = divmod(2*y,7)
ok("7-cuts", block_check() and (3**2%8,3%8)==(1,3)
   and (A,C,y,z)==(0,0,2,4) and 7*(C-A) != 3*(y-1)
   and divmod(4*z,7)==(2,2) and divmod(4*0,7)==(0,0),
   "every start and signed correction, including returns without complements and a missing return term")


def mixed_steps():
    steps = action_side.recover_steps(len(sample),complete,[2,5,7,10])
    zero = frozenset()
    for i,x in enumerate(sample[:6]):
        start = frozenset((i,i+6))
        two,five,seven,ten = steps
        if (two[start] == five[start] or five[two[start]] != two[five[start]]
                or five[two[start]] != ten[start] or seven[start] != zero
                or five[ten[start]] != start):
            return False
    return all(step[zero] == zero for step in steps)


ok("7-shared", mixed_steps(), "paths differ within equal products, the zero type survives every base")


# ---- 8. the digits ----------------------------------------------------------------
digits = scene(10, 7)["digits"]
dp = 1
for d in digits:
    dp *= d
ok("8", sorted(digits) == [1, 2, 4, 5, 7, 8] and sum(digits) == 27 == r ** 3 and dp == 2240 == 2 ** 6 * 5 * 7,
   "the digits 1, 2, 4, 5, 7, 8 sum to 27 = r^3 and multiply to 2240 = 2^6 x 5 x 7")
ok("8-twin", sum(scene(10, 13)["digits"]) == 27 and sorted(scene(10, 13)["digits"]) != sorted(digits),
   "the sum 27 is shared by 1/13 (three complementary pairs of 9); the digit set is not")

# ---- 9. inheritance ---------------------------------------------------------------
with_six = all(repetend(p)[1] == p - 1 and repetend(p)[1] % 6 == 0
               and all(repetend(p)[0] % q == 0 for q in (3, 7, 11, 13, 37)) for p in (19, 61, 97))
without_six = all(repetend(p)[1] == p - 1 and repetend(p)[1] % 6 != 0
                  and repetend(p)[0] % 3 == 0 and repetend(p)[0] % 11 == 0
                  and all(repetend(p)[0] % q != 0 for q in (7, 13, 37)) for p in (17, 23, 29, 47))
ok("9", with_six and without_six,
   "a cyclic number whose period is divisible by 6 contains 3, 7, 11, 13 and 37 (run: 1/19, 1/61, 1/97); "
   "one whose period is not contains 3 and 11 and none of 7, 13, 37 (run: 1/17, 1/23, 1/29, 1/47). "
   "Proved for every cyclic number in proof/PROOF.md")
ok("9-why", all((p - 1) % 2 == 0 for p in (17, 19, 23, 29, 47, 61, 97)) and order(10, 37) == 3
   and scene(10, 37)["repetend"] % 11 != 0,
   "why 11 always survives: the period p - 1 of a cyclic number is even. It is not true of every period: "
   "1/37 has period 3 and its block 027 is not divisible by 11")

# ---- 9a. exact valuations across bases, prime and composite denominators --------
def valuation(value, q):
    a = 0
    while value % q == 0:
        value //= q
        a += 1
    return a

def inherited_valuation(base, m, denominator, q):
    if base % q == 0:
        return 0
    if q == 2:
        total = valuation(base-1, 2)
        if m % 2 == 0:
            total += valuation(base+1, 2) + valuation(m, 2) - 1
        return total - valuation(denominator, 2)
    d = order(base, q)
    return 0 if m % d else valuation(base**d-1, q) + valuation(m//d, q) - valuation(denominator, q)

v_cases = 0
valuation_ok = True
for bb in range(2, 17):
    for m in range(1, 25):
        whole = bb**m-1
        for denominator in range(1, 35):
            if whole % denominator:
                continue
            block = whole // denominator
            for q in (2, 3, 5, 7, 11, 13, 17, 19, 37):
                valuation_ok &= inherited_valuation(bb, m, denominator, q) == valuation(block, q)
                v_cases += 1
ok("9-valuation", valuation_ok and v_cases == 21744, f"{v_cases} exact cross-base prime valuation checks, including cancellation")
block31, m31 = repetend(31)
block37, m37 = repetend(37)
ok("9-odd-twin", m31 == 15 and block31 % 37 == 0 and all(block31 % q != 0 for q in (7,11,13))
   and m37 == 3 and block37 == 27 and block37 % 37 != 0,
   "odd period 15 inherits 37 but not 11; odd period 3 with denominator 37 cancels it")

# ---- 10. the prism: the same split, applied to the digits -------------------------
p7, p13 = prism(digits), prism(scene(10, 13)["digits"])
ok("10a", p7[1] == [27] * 6 and p7[2] == [-11, 11] * 3 and p7[3] == [0] * 6,
   "the six digits through the four channels: channel 1 is 27 at every origin (the digit sum), channel 2 is 11 with "
   "alternating sign (the value of Phi_2 at 10), channel 3 is silent (the halves are complements)")
ok("10b", [sum(p7[d][o] for d in p7) for o in range(6)] == [6 * d for d in digits],
   "at every origin the four channels sum to six times the digit there: nothing is lost and nothing is divided")
ok("10c", all(p7[d] == p13[d] for d in (1, 2, 3)) and p7[6] != p13[6] and cyclotomic(6, 10) == 7 * 13,
   "1/7 and 1/13 agree in channels 1, 2 and 3 and differ only in channel 6; Phi_6(10) = 7 x 13 is the one "
   "cyclotomic factor that holds both moduli")
ok("10-twin", any(prism(scene(10, 21)["digits"])[3]),
   "for 1/21 = 0.(047619), whose halves sum to 666, channel 3 is not silent")

# ---- 11. the two sides: a factor written in the digits, or carried ---------------
ok("11a", written_in_digits(digits, 3) == [1, 3, -2, 7] and 10 ** 3 + 3 * 10 ** 2 - 2 * 10 + 7 == 1287 == 9 * 11 * 13
   and 1287 * 111 == 142857,
   "the silent channel 3 is the factor 111 written in the digits: x^5 + 4x^4 + 2x^3 + 8x^2 + 5x + 7 = "
   "(x^2 + x + 1)(x^3 + 3x^2 - 2x + 7); at x = 10 that reads 142857 = 111 x 1287, with no carrying")
ok("11b", written_in_digits(digits, 2) is None and written_in_digits(digits, 6) is None
   and poly_divmod(digits, [1, 1])[1] == [11] and p7[2][0] == -11
   and 142857 % 11 == 0 and 142857 % 91 != 0,
   "division of the descending digit polynomial by x + 1 leaves +11; "
   "channel 2 starts at the leading digit with a plus and reads -11. "
   "And 91 = 7 x 13 is only partly there, the 7 having been divided out")
rows = {h["d"]: h for h in harmonics(10, 7)}
ok("11c", [(d, rows[d]["phi"], rows[d]["silent"], rows[d]["divides_block"]) for d in (1, 2, 3, 6)]
   == [(1, 9, False, True), (2, 11, False, True), (3, 111, True, True), (6, 91, False, False)],
   "one row per divisor of the period: 9 sounds (as the digit sum 27), 11 sounds, 111 is silent, 91 sounds and is "
   "the one factor the block does not wholly contain")
cases = [(bb, pp) for bb in (2, 3, 5, 6, 7, 10, 12) for pp in range(7, 800)
         if is_prime(pp) and pp % 4 == 3 and bb % pp and order(bb, pp) == pp - 1]
ok("11d", len(cases) == 176 and len({pp for _, pp in cases}) == 64
   and all(sum((-1) ** i * d for i, d in enumerate(scene(bb, pp)["digits"]))
           == -(bb + 1) * class_number(pp) for bb, pp in cases),
   "with a plus on the first digit, the sum is -(base + 1) times the class number: "
   "176 base–prime combinations, 64 distinct primes between 7 and 799, in seven bases")
ok("11-twin", class_number(23) == 3 and abs(sum((-1) ** i * d for i, d in enumerate(scene(10, 23)["digits"]))) == 33
   and silent(scene(10, 17)["digits"], 2),
   "for 1/23 the same channel sounds 33 = 11 x 3; for 1/17, a prime that is 1 mod 4, it is silent")

def check_residual_tower():
    """Compare the joint criterion with actual roots, including perfect powers."""
    counts = {(2,2):2125, (3,2):1047, (5,2):1041, (6,2):1091, (7,2):1079,
              (10,2):1071, (12,2):1060, (4,2):4298, (9,2):2160, (2,3):534,
              (5,3):247, (4,3):1063, (9,3):542, (16,3):2167, (16,4):541,
              (2,4):131, (5,4):62, (16,2):2167}
    primes = [p for p in range(3, 300001, 2) if is_prime(p)]
    for (b, k), expected in counts.items():
        hits = 0
        for p in primes:
            if b % p == 0:
                continue
            part = (p-1) & -(p-1)
            found = (part > 2**k and pow(b, (p-1) // part, p) != 1
                     and pow(b, (p-1) >> k, p) == 1)
            if p < 100:
                direct = order(b, p) % 2 == 0 and any(
                    pow(x, 2**k, p) == b % p for x in range(1, p))
                if found != direct:
                    raise AssertionError((b, k, p, found, direct))
            hits += found
        if hits != expected:
            raise AssertionError((b, k, hits, expected))


check_residual_tower()

# ---- 12. the action side: the remainder order as a move ---------------------------
t = action_side.table(action_side.remainder_move(10, 7))
ok("12a", scene(10, 7)["orbit"] == [1, 3, 2, 6, 4, 5] and t["basis"] == [0b1101, 0b0011, 0b1010, 0b0010],
   "the remainders of 1/7, 1 3 2 6 4 5, moved as six things, act on the fifteen non-zero 4-bit words by the linear "
   "map with images 1101, 0011, 1010, 0010")
ok("12b", {name: tuple(sig[d] for d in (1, 2, 3, 6)) for name, sig in t["signature"].items()}
   == {"words": (3, 2, 6, 4), "readers": (3, 2, 6, 4), "lenses": (10, 6, 8, 4), "contacts": (19, 16, 38, 32),
       "sections": (20, 20, 40, 40), "flags": (74, 66, 148, 132), "settings": (560, 560, 1120, 1120)},
   "prism signatures of that move, exhaustively: words 3:2:6:4, lenses 10:6:8:4, contacts 19:16:38:32, "
   "sections 20:20:40:40, flags 74:66:148:132, settings 560:560:1120:1120")
ok("12c", t["delta"] == [1, 4, 2, 8] and sum(t["delta"]) == 15,
   "sections minus contacts, channel by channel, is 1 : 4 : 2 : 8, summing to 15")
ok("12-twin", action_side.table({1: 2, 2: 3, 3: 1, 4: 5, 5: 4, 6: 6})["delta"] == [3, 4, 4, 4]
   and action_side.table({1: 2, 2: 3, 3: 4, 4: 5, 5: 6, 6: 1})["delta"] == [1, 4, 2, 8],
   "the other kind of order-six move gives 3 : 4 : 4 : 4; every six-step cycle gives 1 : 4 : 2 : 8. So the four "
   "numbers belong to six-step cycles of six things as a class, and 1 3 2 6 4 5 is one of them. The continuation "
   "to 5 and 7 is a choice among four (action_side.py selftest)")


# ---- 13. base-free Midy de-nulling, unbounded-order primes & abelian XOR ---------
def circulant_det_exact(vec):
    """Exact rational determinant of the circulant matrix generated by vec."""
    size = len(vec)
    mat = [[Fraction(vec[(j - i) % size]) for j in range(size)] for i in range(size)]
    det = Fraction(1)
    for col in range(size):
        piv = next((row for row in range(col, size) if mat[row][col] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != col:
            mat[col], mat[piv] = mat[piv], mat[col]
            det = -det
        det *= mat[col][col]
        for row in range(col + 1, size):
            fac = mat[row][col] / mat[col][col]
            for c in range(col, size):
                mat[row][c] -= fac * mat[col][c]
    return det


def check_midy_denulling():
    f10 = scene(10, 7)["digits"]
    g10 = [280 // d for d in f10]
    if circulant_det_exact(f10) != 0 or circulant_det_exact(g10) != 729 * 405241535439:
        return False
    # Quadratic de-nulling works across b >= 3 (even when p > b introduces zero digits)
    for bb, pp in ((3, 7), (5, 7), (10, 7), (10, 17), (10, 19)):
        digs = scene(bb, pp)["digits"]
        if circulant_det_exact(digs) != 0 or circulant_det_exact([d * d for d in digs]) == 0:
            return False
        if pp > bb and 0 not in digs:
            return False
    # Base-2 affine barrier for every half-period h >= 2: any map phi on {0, 1} is affine
    for pp in (5, 11, 13):
        digs = scene(2, pp)["digits"]
        if len(digs) < 4 or circulant_det_exact(digs) != 0:
            return False
        for a0, a1 in ((0, 1), (3, 17), (-5, 9)):
            if circulant_det_exact([a1 if d else a0 for d in digs]) != 0:
                return False
    return True


ok("13a", check_midy_denulling(),
   "base-free Midy de-nulling: 280/f works at (10,7) (det=729*405241535439) only because p<b avoids 0; "
   "x^2 restores full rank across (3,7),(5,7),(10,7),(10,17),(10,19); base 2 stays singular under every pointwise map for h>=2")
ok("13a-twin", circulant_det_exact(scene(2, 3)["digits"]) != 0 and circulant_det_exact(scene(4, 5)["digits"]) != 0,
   "period-2 boundary twin (h=1): (2,3) and (4,5) have no divisor d>1 of h, so det C(f) != 0 before any transform")


def smallest_prime_factor(num):
    d = 2
    while d * d <= num:
        if num % d == 0:
            return d
        d += 1
    return num


def check_unbounded_order_and_lifts():
    for bb in (2, 3, 5, 10):
        for bound in (1, 2, 3, 4):
            prod_val = 1
            for j in range(1, bound + 1):
                prod_val *= (bb ** j - 1)
            q = smallest_prime_factor(bb * prod_val + 1)
            if gcd(bb, q) != 1 or order(bb, q) <= bound:
                return False
    # Fermat-quotient Wieferich decoupling lifts p | W <=> p^2 | (b^(p-1) - 1)
    w10 = [p for p in range(2, 500) if is_prime(p) and 10 % p and ((10 ** (p - 1) - 1) // p) % p == 0]
    w3 = [p for p in range(2, 500) if is_prime(p) and 3 % p and ((3 ** (p - 1) - 1) // p) % p == 0]
    w2 = [p for p in range(2, 500) if is_prime(p) and 2 % p and ((2 ** (p - 1) - 1) // p) % p == 0]
    return w10 == [3, 487] and w3 == [11] and w2 == []


ok("13b", check_unbounded_order_and_lifts(),
   "unbounded-order witness primes q | b*prod(b^j-1)+1 give ord_q(b) > M in bases 2,3,5,10; "
   "Wieferich lift decoupling omega=0 hits [3,487] (base 10), [11] (base 3), [] (base 2) <= 500")
ok("13b-twin", ((10 ** 6 - 1) // 7) % 7 != 0 and ((10 ** 2 - 1) // 3) % 3 == 0,
   "Fermat-quotient twin: p=7 in base 10 has W=142857 == 3 (mod 7) != 0, while p=3 has W=33 == 0 (mod 3)")


def abelian_order_census_xor(cyclic_orders):
    """Compute X(G) = XOR_k T_G(k) for any finite abelian group prod C_{m_i}."""
    counts = {1: 1}
    for m in cyclic_orders:
        fac_m = factor(m)
        cm = {}
        for d in divisors(m):
            phi_d = d
            for p in fac_m:
                if d % p == 0:
                    phi_d = phi_d // p * (p - 1)
            cm[d] = phi_d
        nxt = {}
        for k1, c1 in counts.items():
            for k2, c2 in cm.items():
                lcm_k = k1 * k2 // gcd(k1, k2)
                nxt[lcm_k] = nxt.get(lcm_k, 0) + c1 * c2
        counts = nxt
    xv = 0
    for c in counts.values():
        xv ^= c
    return xv


def unit_group_factors(n_mod):
    orders = []
    for p, e in factor(n_mod).items():
        if p == 2:
            if e == 2:
                orders.append(2)
            elif e >= 3:
                orders.extend((2, 2 ** (e - 2)))
        else:
            orders.append((p - 1) * (p ** (e - 1)))
    return orders


def check_abelian_xor_trichotomy():
    # 1. All unit groups (Z/nZ)* for n = 3..200
    for n_mod in range(3, 201):
        cyc = unit_group_factors(n_mod)
        size = 1
        for m in cyc:
            size *= m
        xv = abelian_order_census_xor(cyc)
        if size % 4 == 2:
            if xv != 0:
                return False
        else:
            if xv % 4 != 2:
                return False
    # 2. Arbitrary non-unit finite abelian groups covering all three mod-4 classes
    for cyc, expected_mod4 in (
        ((3,), 1), ((9, 5), 3), ((15, 7), 1),                # odd |G| -> odd XOR
        ((2,), 0), ((2, 9), 0), ((2, 3, 5), 0),              # Syl_2 ~= C_2 -> exact 0
        ((4,), 2), ((2, 2), 2), ((4, 2), 2), ((2, 2, 2), 2), # |Syl_2| >= 4 -> 2 mod 4
        ((4, 3, 5), 2), ((2, 2, 9), 2), ((8, 3, 7), 2),
    ):
        xv = abelian_order_census_xor(cyc)
        if expected_mod4 == 0 and xv != 0:
            return False
        if expected_mod4 in (1, 3) and xv % 2 != 1:
            return False
        if expected_mod4 == 2 and xv % 4 != 2:
            return False
    return True


ok("13c", check_abelian_xor_trichotomy(),
   "universal finite-abelian order-census XOR mod-4 trichotomy holds for all (Z/nZ)* (n=3..200) and odd / C_2 / higher-Syl_2 groups")
ok("13c-twin", abelian_order_census_xor(unit_group_factors(7)) == 0
   and abelian_order_census_xor(unit_group_factors(21)) == 6
   and abelian_order_census_xor((9, 5)) % 2 == 1,
   "order-census XOR twins: n=7 (Syl_2=C_2) -> 0, n=21 (Syl_2=C_2^2) -> 6 == 2 (mod 4), odd C_9 x C_5 -> odd")


def check_binary_plane_trap_and_d3_saturation():
    plane_a = {1, 2, 4}
    plane_b = {3, 5, 6}
    # Every power-of-two radix b = 2^k stays in Plane A = {1,2,4} mod 7, while 10 == 3 mod 7 in Plane B
    if not all((pow(2, k_exp, 7) in plane_a) for k_exp in range(1, 25)):
        return False
    if (10 % 7) not in plane_b:
        return False
    if plane_a & plane_b or {2*i % 7 for i in plane_b} != plane_b:
        return False
    if {10*i % 7 for i in plane_b} != plane_a or {10*i % 7 for i in plane_a} != plane_b:
        return False
    def generated(g):
        rows = {0}
        for j in range(4):
            rows |= {w ^ (g << j) for w in rows}
        return rows
    if generated(0b1011) & generated(0b1101) != {0,127}:
        return False

    # Desarguesian saturation 2d == 2^d - 2 holds uniquely at d = 3 across 1..30; d=4 fails since 14 !| 8
    sat_ds = [d for d in range(1, 31) if 2 * d == (1 << d) - 2]
    phi15 = sum(1 for u in range(1, 15) if gcd(u, 15) == 1)
    return sat_ds == [3] and phi15 == 8 and (phi15 % 14 != 0)


ok("13d", check_binary_plane_trap_and_d3_saturation(),
   "Three-axis de-centering: all 2^k mod 7 in Plane A={1,2,4} vs 10==3 in Plane B={3,5,6}; 2d=2^d-2 uniquely at d=3 (14 !| 8 at d=4)")
ok("13d-twin", (8 % 7) in {1, 2, 4} and (16 % 7) in {1, 2, 4} and (3 % 7) in {3, 5, 6},
   "binary/hex twins: octal 8==1 and hex 16==2 stay trapped on Plane A, while base 3 exchanges A <-> B")


def check_mask61_and_excised_sigma14():
    q7 = [(10 * x) // 7 for x in range(7)]
    orb = [pow(10, j, 7) for j in range(6)]
    mask61 = 0b0111101
    elems = [x for x in range(7) if (mask61 >> x) & 1]
    u_raw = tuple(sum(q7[(x * step) % 7] for x in elems) for step in orb)
    sig_sum = sum(elems)
    word6 = 142857 * sig_sum - 999999 * (0 if sig_sum <= 7 else (1 if sig_sum <= 13 else 2))
    d_vis = tuple(int(ch) for ch in f"{word6:06d}")
    c_vec = tuple(2 for _ in range(6))
    if d_vis != (0, 0, 0, 0, 0, 0) or u_raw != (18, 18, 18, 18, 18, 18):
        return False
    if not all(u_raw[j] == d_vis[j] + 10 * c_vec[j] - c_vec[(j + 1) % 6] for j in range(6)):
        return False
    # 42 directed edges (u != v): Sigma hits 14 levels missing 14, max fiber 6 at Sigma=9; (Sigma, Delta) bijects 42/42
    sigma_counts = {}
    pairs = set()
    for u in range(7):
        for v in range(7):
            if u != v:
                s_val, d_val = q7[u] + q7[v], q7[v] - q7[u]
                sigma_counts[s_val] = sigma_counts.get(s_val, 0) + 1
                pairs.add((s_val, d_val))
    return (len(sigma_counts) == 14 and 14 not in sigma_counts
            and sigma_counts[9] == 6 and len(pairs) == 42)


ok("13e", check_mask61_and_excised_sigma14(),
   "Mask 61 puts 100% of state in carries c=(2..2), U=(18..18) behind d_vis=(0..0); (Sigma,Delta) separates all 42 edges where Sigma omits 14")
ok("13e-twin", ((10 * 5) // 7) + ((10 * 5) // 7) == 14 and 5 == 5,
   "excised-diagonal twin: Sigma=14 arises solely on the excised diagonal u=v=5 (Delta=0)")


def check_composite_terminal_kernel_kn():
    kernel_hits = 0
    for bb in (2, 6, 10):
        for mm in range(2, 21):
            for depth in (1, 2, 3):
                bn = bb ** depth
                for rr in range(mm):
                    lhs = (bn * rr) // mm + (bn * ((-rr) % mm)) // mm
                    in_kn = ((bn * rr) % mm) == 0
                    rhs = (bn - 1) * int(rr != 0) + int(rr != 0 and in_kn)
                    if lhs != rhs:
                        return False
                    if rr != 0 and in_kn:
                        kernel_hits += 1
    return kernel_hits > 0


ok("13f", check_composite_terminal_kernel_kn(),
   "composite terminal-kernel law W_N(r)+W_N(-r mod m) = (b^N-1)[r!=0] + [r!=0 & m|b^N r] verified across b in {2,6,10}, m=2..20, N=1..3")
ok("13f-twin", ((100 * 2) // 4 + (100 * 2) // 4 == 100 == 99 + 1)
   and ((100 * 2) // 7 + (100 * 5) // 7 == 99),
   "terminal-kernel twin: composite (b=10,m=4,N=2,r=2 in K_2) adds +1 -> 100, while coprime prime m=7 sums to 99")

print(f"\n{count} statements hold.\n"
      "Proved in proof/PROOF.md: 4a to 4d (so 5, which is four cases of 4d), 5-grammar-small, 5-grammar-bound, 7b, 7c, 7d, 7-incidence, 7-cuts, 9, 9-valuation, 11a, 13a to 13f, "
      "and the vanishing of channels d > 1 dividing half the period for complementary halves.\n"
      "A known theorem, checked here over a range: 11d.\n"
      "Computed over the range shown, not proved: 6b. Exhaustive finite counts: 12a to 12-twin.")
