#!/usr/bin/env python3
"""Finite checks for A three-eighths lower bound for monotone graph properties.

Version 1.0.0. Run with python3 -I -B verify.py. All inputs are below.
Only integer arithmetic is used. A failed check raises AssertionError.
"""

from collections import Counter
from itertools import combinations, permutations, product
from math import isqrt


def check(condition, message):
    if not condition:
        raise AssertionError(message)


# Section 4 lists the slots in this order. The last slot controls the interior
# of the remainder. It is fixed to zero in each equation, but can be set to one
# in a comparison between patterns.
CORE = range(4)
CROSS = tuple(combinations(CORE, 2))
SLOTS = CROSS + tuple((i, i) for i in CORE) + tuple((i, 4) for i in range(5))
BIT = {pair: 1 << j for j, pair in enumerate(SLOTS)}
ALL = (1 << len(SLOTS)) - 1
ID = (0, 1, 2, 3, 4)
SWAP = (1, 0, 2, 3, 4)

# Each string runs from the lowest bit to the highest. '?' means free.
# A transposition groups free slots into orbits before signs are computed.
TABLE = (
    (SWAP, "?????? 1110 1110 0"),
    (SWAP, "0????? ??10 1110 0"),
    (SWAP, "0????? 00?? 0011 0"),
    (SWAP, "1????? ??00 1100 0"),
    (SWAP, "1????? ??00 1101 0"),
    (ID,   "?????? 0000 0101 0"),
    (ID,   "?????? 0000 0111 0"),
    (ID,   "?????? 1000 1000 0"),
    (ID,   "?????? 1000 1001 0"),
    (ID,   "?????? 1000 1101 0"),
    (ID,   "?????? 1100 1100 0"),
    (ID,   "0????? 00?? 0011 0"),
    (ID,   "1????? ??00 1100 0"),
)


def bit(a, b):
    return BIT[min(a, b), max(a, b)]


def slots(h):
    return (e for e in SLOTS if h & BIT[e])


def indices(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def relabel(h, perm):
    return sum(bit(perm[i], perm[j]) for i, j in slots(h))


def orbits_on_patterns(size):
    """Group masks by S4, leaving the remainder fixed."""
    reps = []
    label = [-1] * size
    for h in range(size):
        if label[h] != -1:
            continue
        for p in permutations(CORE):
            g = relabel(h, p + (4,))
            check(0 <= g < size and label[g] in (-1, len(reps)), "orbit overlap")
            label[g] = len(reps)
        reps.append(h)
    check(-1 not in label, "missing pattern")
    return reps, label


def check_four_vertices():
    """Exhaust just the unlabelled, ordinary, loop-free four-vertex case."""
    reps, label = orbits_on_patterns(64)
    check(len(reps) == 11, "wrong number of four-vertex types")
    covers = {(label[h], label[h | (1 << i)]) for h in range(64) for i in range(6)}
    count = 0
    for table in product((0, 1), repeat=len(reps)):
        if table[label[0]] or not table[label[63]]:
            continue
        if any(table[a] > table[b] for a, b in covers):
            continue
        total = sum((-1) ** bin(h).count("1") * table[label[h]] for h in range(64))
        check(total != 0, "zero four-vertex alternating sum")
        count += 1
    check(count == 22, "unexpected four-vertex count")
    print("Nonconstant increasing four-vertex tables with nonzero sum:", count)


def exchange(h, i):
    """Upper pattern after exchanging the remainder with part of block i."""
    dest = [(v,) for v in range(5)]
    dest[4] = (i,)
    dest[i] = (i, 4)
    g = 0
    for u, v in slots(h):
        for a in dest[u]:
            for b in dest[v]:
                g |= bit(a, b)
    return g


def comparisons(reps, label):
    """up[i] contains every type forced to 1 by setting type i to 1."""
    up = []
    for h in reps:
        successors = {label[h | b] for b in BIT.values()}
        successors.update(label[exchange(h, i)] for i in CORE)
        successors.add(label[h])
        up.append(sum(1 << j for j in successors))
    # Warshall's transitive closure, with one integer per row.
    for j in range(len(reps)):
        mark = 1 << j
        for i, row in enumerate(up):
            if row & mark:
                up[i] |= up[j]
    down = [0] * len(reps)
    for i, row in enumerate(up):
        for j in indices(row):
            down[j] |= 1 << i
    return up, down


def make_row(perm, spec, label):
    check(perm in (ID, SWAP), "unrecognised action")
    spec = spec.replace(" ", "")
    check(len(spec) == len(SLOTS) and set(spec) <= set("01?"), "slot data")
    check(spec[-1] == "0" and "?" not in spec[10:], "remainder not pinned")
    shape = spec[:6].count("?"), spec[6:10].count("?")
    check(shape in ((6, 0), (5, 2)), "insufficient number of free edges")
    if shape == (5, 2):
        # The prefix in Section 5 needs two empty blocks, or an absent
        # complete cut and a third empty block disjoint from that cut.
        empty = {j for j in CORE if spec[6 + j] == "0"}
        cut_and_block = any(spec[i] == "0" and empty - {a, b}
                            for i, (a, b) in enumerate(CROSS))
        check(len(empty) >= 2 or cut_and_block, "cannot place the query prefix")
    present = sum(b for b, c in zip(BIT.values(), spec) if c == "1")
    free = sum(b for b, c in zip(BIT.values(), spec) if c == "?")
    check(relabel(present, perm) == present and relabel(free, perm) == free,
          "fixed answers or free slots are not invariant")
    orbits = []
    unseen = free
    while unseen:
        b = unseen & -unseen
        orbit = b | relabel(b, perm)  # both allowed permutations square to 1
        check(orbit & unseen == orbit, "orbit data")
        orbits.append(orbit)
        unseen ^= orbit
    row = Counter()
    for take in product((0, 1), repeat=len(orbits)):
        h = present | sum(b for u, b in zip(take, orbits) if u)
        row[label[h]] += (-1) ** sum(take)
    check(sum(row.values()) == 0, "incorrect signs")
    return {i: c for i, c in row.items() if c}, len(orbits)


def solve(rows, up, down, zeros, ones):
    """Exhaust both values of a pivot. Prune only by implications and bounds."""
    nodes = leaves = depth = 0
    active = 0
    for row in rows:
        for j in row:
            active |= 1 << j

    def visit(z, o, level):
        nonlocal nodes, leaves, depth
        nodes += 1
        depth = max(level, depth)
        while True:
            if z & o:
                leaves += 1
                return
            before = z | o
            shortest = None
            for row in rows:
                fixed = sum(c for j, c in row.items() if (o >> j) & 1)
                unknown = [(j, c) for j, c in row.items() if not ((z | o) >> j) & 1]
                low = fixed + sum(min(c, 0) for j, c in unknown)
                high = fixed + sum(max(c, 0) for j, c in unknown)
                if not low <= 0 <= high:
                    leaves += 1
                    return
                for j, c in unknown:
                    # Remove c's interval, then try each proposed value.
                    left, right = low - min(c, 0), high - max(c, 0)
                    if not left <= 0 <= right:
                        o |= up[j]       # zero is impossible
                    if not left <= -c <= right:
                        z |= down[j]     # one is impossible
                if z & o:
                    leaves += 1
                    return
                if unknown and (shortest is None or len(unknown) < len(shortest)):
                    shortest = unknown
            if before == z | o:
                break
        if shortest is None:
            # All terms are assigned. The set of ones is upward closed,
            # so setting every remaining variable to zero is consistent.
            return o
        # Only the speed depends on this heuristic. Refuting a node
        # requires refuting both children.
        live = active & ~(z | o)

        def score(term):
            j, c = term
            return ((1 + bin(up[j] & live).count("1")) *
                    (1 + bin(down[j] & live).count("1")) * abs(c))

        j, _ = max(shortest, key=score)
        check(live & (1 << j), "branching on a determined variable")
        model = visit(z | down[j], o, level + 1)
        if model is not None:
            return model
        return visit(z, o | up[j], level + 1)

    model = visit(zeros, ones, 0)
    if model is not None:
        return model
    check(nodes == 2 * leaves - 1, "missing branch")
    print("Initially undecided types used in equations:", bin(active & ~(zeros | ones)).count("1"))
    print("Contradiction leaves, nodes, maximum branch depth:", leaves, nodes, depth)
    return None


def direct_sum(perm, spec, value):
    """Use individual free-slot bits, filtering for invariant choices."""
    spec = spec.replace(" ", "")
    present = sum(b for b, c in zip(BIT.values(), spec) if c == "1")
    free = [b for b, c in zip(BIT.values(), spec) if c == "?"]
    total = 0
    for choices in product((0, 1), repeat=len(free)):
        mask = present | sum(b for b, x in zip(free, choices) if x)
        if relabel(mask, perm) == mask:
            count = sum(1 for b in free if mask & b and b <= relabel(b, perm))
            total += (-1) ** count * value(mask)
    return total


def check_patterns():
    reps, label = orbits_on_patterns(ALL + 1)
    check(len(reps) == 1992, "unexpected number of decorated types")
    up, down = comparisons(reps, label)
    star = sum(BIT[e] for e in SLOTS if 0 in e)
    cut = sum(BIT[i, j] for i, j in SLOTS if i < 3 <= j)
    zeros = down[label[ALL ^ star]]
    ones = up[label[star]] | up[label[cut]]
    check(not zeros & ones, "contradictory starting values")
    rows, sizes = zip(*(make_row(p, spec, label) for p, spec in TABLE))
    print("Decorated types:", len(reps))
    print("Free core orbits by row:", *sizes)
    print("Initially forced zero and one:", bin(zeros).count("1"), bin(ones).count("1"))
    check(len(rows) == 13, "unexpected row count")
    check(sizes == (4, 4, 5, 4, 4, 6, 6, 6, 6, 6, 6, 7, 7), "Table 1 orbit counts")
    check(sum(1 << size for size in sizes) == 736, "number of signed terms")
    check((bin(zeros).count("1"), bin(ones).count("1")) == (240, 324),
          "initial implications")
    check(solve(rows, up, down, zeros, ones) is None, "all rows can vanish")
    # Positive controls. Omit each row in turn and check the returned
    # table against the original comparisons and uncollected sums.
    for i in range(len(rows)):
        model = solve(rows[:i] + rows[i + 1:], up, down, zeros, ones)
        check(model is not None, "expected a table after omitting one row")

        def value(h):
            return (model >> label[h]) & 1

        check(value(star) and value(cut) and not value(ALL ^ star), "initial values")
        for h in reps:
            if value(h):
                check(all(value(h | b) for b in BIT.values()), "monotonicity")
                check(all(value(exchange(h, j)) for j in CORE), "exchange")
        nonzero = [j for j, (p, s) in enumerate(TABLE) if direct_sum(p, s, value)]
        check(nonzero == [i], "unexpected pattern of nonzero orbit sums")
    print("Tables with exactly one nonzero row, one for each omission:", len(rows))


def check_edge_orbits():
    """Small concrete actions, built on individual vertices and pairs."""
    cases = 0
    for q, primitive in ((2, 1), (3, 2), (4, 2), (5, 2)):
        # F4 is represented modulo X^2+X+1, with X encoded as 2.
        def multiply(x):
            if q == 4:
                return (0, 2, 3, 1)[x]
            return (primitive * x) % q

        for t in (1, q):
            vertices = tuple((i, x) for i in range(5)
                             for x in range(t if i == 4 else q))
            pairs = tuple(combinations(vertices, 2))
            translations = []
            for i in CORE:
                for offset in range(1, q):
                    tr = dict(zip(vertices, vertices))
                    for x in range(q):
                        y = (x ^ offset) if q == 4 else (x + offset) % q
                        tr[i, x] = (i, y)
                    translations.append(tr)
            for perm in (ID, SWAP):
                h = {}
                for i, x in vertices:
                    twist = i != 4 and not (perm == SWAP and i == 0)
                    h[i, x] = (perm[i], multiply(x) if twist else x)
                generators = translations + [h]
                unseen = set(pairs)
                actual = set()
                while unseen:
                    todo = [unseen.pop()]
                    for a, b in todo:
                        for g in generators:
                            e = tuple(sorted((g[a], g[b])))
                            if e in unseen:
                                unseen.remove(e)
                                todo.append(e)
                    actual.add(frozenset(todo))

                # A core interior or a core pair of blocks is one slot.
                # Attachments are split by the individual remainder vertex.
                expected = {}
                for e in pairs:
                    (a, x), (b, y) = e
                    if a == 4:
                        key = ("fixed", x, y)
                    elif b == 4:
                        key = ("attachment", min(a, perm[a]), y)
                    else:
                        key = ("core", min(bit(a, b), bit(perm[a], perm[b])))
                    expected.setdefault(key, []).append(e)
                check(actual == {frozenset(s) for s in expected.values()}, "edge orbits")
                cases += 1
    print("Concrete group actions with matching pair orbits:", cases)


def check_attachment_example():
    """Evaluate the nine-vertex example of Section 5.2 on actual graphs."""
    # Row 2 has four two-vertex blocks and a single outside vertex.
    blocks = tuple((2*i, 2*i+1) for i in CORE) + ((8,),)

    def value(mask):
        degree = [0] * 9
        for i, j in slots(mask):
            pairs = (combinations(blocks[i], 2) if i == j
                     else product(blocks[i], blocks[j]))
            for u, v in pairs:
                degree[u] += 1
                degree[v] += 1
        return int(8 in degree or (min(degree) > 0 and sum(degree) >= 24))

    perm, pattern = TABLE[1]
    cross, inside, attach, remainder = pattern.split()
    check(perm == SWAP and attach == "1110", "example needs row 2 attachments")
    sums = [direct_sum(perm, cross + inside + taken + remainder, value)
            for taken in ("0000", "1100", "0010", "1110")]
    check(sums == [0, 0, 1, 1], "nine-vertex attachment example")
    print("Row 2 sums for neither attachment, a, b, both:", *sums)


def check_orders():
    powers = set()
    for p in range(2, 125):
        if any(p % i == 0 for i in range(2, p)):
            continue
        q = p
        while q < 125:
            powers.add(q)
            q *= p
    exceptions = []
    for n in range(8, 125):
        q = max(q for q in powers if 4 * q <= n)
        if n <= 5 * q:
            continue
        exceptions.append(n)
        if n in powers:
            check(n * (n - 1) // 2 >= 6 * q * q + q - 1, "prime power exception")
        else:
            check(n == 26 and 13 in powers and 25 in powers and
                  min(25 * 24 // 2, 13 ** 2) >= 6 * q * q + q - 1, "exceptional order")
    check(exceptions == [11, 26, 27], "prime power arithmetic")
    print("Orders 8 through 124 outside the four-block interval:", *exceptions)


def check_coverage():
    """Verify the finite arithmetic in the elementary alternative in Appendix C."""
    primes = (
        31, 37, 43, 53, 61, 73, 89, 109, 131, 163, 199,
        241, 293, 359, 443, 547, 683, 853, 1063, 1327, 1657, 2069,
        2579, 3221, 4021, 5023, 6277, 7841, 9791, 12227, 15277, 19087, 23857,
        29819, 37273, 46591, 58237, 72767, 90947, 113683, 142099, 177623,
        222023, 277513,
    )
    check(len(primes) == 44 and primes[0] == 31 and primes[-1] >= 2**18,
          "coverage endpoints")
    for p in primes:
        check(all(p % d for d in range(2, isqrt(p) + 1)), "composite in prime list")
    check(all(a < b and 4*b <= 5*a for a, b in zip(primes, primes[1:])),
          "gap in prime list")
    residues = [m - m//2 - m//3 - m//5 + m//30 for m in range(30)]
    check(set(residues) == {0, 1}, "unexpected factorial weight")
    check([m for m in range(30) if residues[m]] ==
          [1, 2, 3, 4, 5, 7, 8, 9, 11, 13, 14, 17, 19, 23, 29],
          "residues of weight one")
    check(2**18 > 50 * 10 * 19**2, "analytic threshold")
    print("Elementary coverage: 44 primes and 30 residue classes checked.")


if __name__ == "__main__":
    check_four_vertices()
    check_patterns()
    check_edge_orbits()
    check_attachment_example()
    check_orders()
    check_coverage()
    print("PASS: finite checks only. See main.pdf for the general argument.")
