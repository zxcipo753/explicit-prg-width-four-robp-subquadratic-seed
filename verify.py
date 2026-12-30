#!/usr/bin/env python3
"""Deterministic finite checks for the ordered width-four construction.

Run OMP_NUM_THREADS=1 python3 -I -B verify.py with the accompanying
generator.py in the same folder. Uses only the standard library.
Small exact examples test identities and probability bounds.
They do not prove asymptotic estimates by extrapolation.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from pathlib import Path
from random import Random
from types import ModuleType


def require(ok, message):
    if not ok:
        raise AssertionError(message)


DECODER_SHA256 = "5fc04303664c44d89cf2b09014440ed4f1407d9512fd5d73c656beb526fcd5f5"


def load_decoder():
    # -I excludes the script directory. Execute precisely the checked source
    # bytes, independently of the import path and any cached bytecode.
    path = Path(__file__).resolve().with_name("generator.py")
    source = path.read_bytes()
    require(sha256(source).hexdigest() == DECODER_SHA256, "unexpected generator.py")
    module = ModuleType("generator")
    module.__file__ = str(path)
    exec(compile(source, module.__file__, "exec"), module.__dict__)
    return module


gen = load_decoder()


def later(f, g):
    """Apply f first, then g."""
    return tuple(g[i] for i in f)


def all_bits(n):
    return product((0, 1), repeat=n)


def counts_from(program, start):
    w = len(program[0][0])
    law = [int(i == start) for i in range(w)]
    laws = [law]
    for layer in program:
        updated = [0] * w
        for f in layer:
            for state, mass in enumerate(law):
                updated[f[state]] += mass
        law = updated
        laws.append(law)
    return laws


def check_leaf_polynomial():
    # A degree-four field in a polynomial basis. The shifted root argument
    # works equally in a tower basis.
    def mul(x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            x = (x << 1) ^ (19 if x & 8 else 0)
            y >>= 1
        return z

    field = range(16)
    for x in range(1, 16):
        require(len({mul(x, y) for y in field}) == 16, "field permutation")
    n = 7
    total = 0
    for offset in range(16):
        columns = []
        for i in range(1, n + 1):
            values = []
            for x in field:
                v = 1
                for _ in range(i):
                    v = mul(v, x ^ ((offset * i + i * i) % 16))
                values.append(v)
            columns.append(values)
        for mask in range(1, 1 << n):
            roots = 0
            for x in field:
                v = 0
                for i in range(n):
                    if (mask >> i) & 1:
                        v ^= columns[i][x]
                roots += int(v == 0)
            require(roots <= mask.bit_length(), "indexed monomial root bound")
            total += 1
    return total


def check_convolution():
    # Small explicit distributions with repetitions, arbitrary rare events
    # and a disjoint Walsh toggle. Use integer numerators throughout.
    size = 16
    signs = [[(-1) ** bin(i & j).count("1") for j in range(size)] for i in range(size)]
    count = 0
    for row in (list(range(size)), list(range(1, size)), [0, 3, 5, 8, 9, 15, 1]):
        m = len(row)
        bias = max(abs(sum(signs[i][z] for z in row)) for i in range(1, size))
        for support in range(16):
            event = [int((support >> (x & 3)) & 1) for x in range(size)]
            means = [sum(event[x ^ z] for z in row) for x in range(size)]
            cross = sum(
                event[x ^ y] * event[x ^ z]
                for x in range(size)
                for y in row
                for z in row
            )
            require(cross == sum(a * a for a in means), "two-shift mean")
            require(
                size * cross - (sum(event) * m) ** 2 <= size * bias * bias * sum(event),
                "relative variance",
            )
            for mask in range(size):
                for outside in (4, 8, 12):
                    values = [
                        sum(signs[outside][z] * event[x ^ (mask & z)] for z in row)
                        for x in range(size)
                    ]
                    require(
                        sum(v * v for v in values) <= bias * bias * sum(event),
                        "mixed character estimate",
                    )
                    count += 1
    return count


S3 = tuple(permutations(range(3)))
ID3 = (0, 1, 2)
TRANS = tuple(p for p in S3 if p != ID3 and later(p, p) == ID3)
RANK2 = tuple(p for p in product(range(3), repeat=3) if len(set(p)) == 2)


def fixed(f):
    return next(i for i in range(3) if f[i] == i)


def check_group():
    # Common-sign product pairs and all their linear projections.
    def pair_mul(x, y):
        e, a, b = x
        f, u, v = y
        return e * f, (a * f + u) % 3, (b * f + v) % 3

    def projection(x, u, v):
        e, a, b = x
        return tuple((e * i + a * u + b * v) % 3 for i in range(3))

    pairs = list(product((1, -1), range(3), range(3)))
    for x, y in product(pairs, repeat=2):
        for u, v in product(range(3), repeat=2):
            require(
                projection(pair_mul(x, y), u, v)
                == later(projection(x, u, v), projection(y, u, v)),
                "common-sign projection",
            )

    # Each matrix is scaled by 6 on the zero-sum plane in R^3.
    def signed(f, sig):
        return [
            [3 * (int(i == j) + sig * int(f[j] == i)) - (1 + sig) for j in range(3)]
            for i in range(3)
        ]

    for f in S3:
        if f == ID3 or f in TRANS:
            continue
        for sig in (-1, 1):
            q = signed(f, sig)
            for i, j in product(range(3), repeat=2):
                require(
                    sum(row[i] * row[j] for row in q)
                    == (3 if sig == 1 else 9) * (3 * int(i == j) - 1),
                    "cycle norm",
                )
    for f, g, p, s, t in product(TRANS, TRANS, S3, (-1, 1), (-1, 1)):
        a, b = signed(f, s), signed(g, t)
        norm_sq = sum(
            sum(b[i][p[k]] * a[k][j] for k in range(3)) ** 2
            for i, j in product(range(3), repeat=2)
        )
        aligned = p[fixed(f)] == fixed(g)
        require(norm_sq <= 6**4, "projection bound")
        if not aligned:
            require(4 * norm_sq <= 3 * 6**4, "unaligned pair bound")

    count = 0
    for length in range(5):
        for inside in product(S3[1:], repeat=length):
            for f, g in product(TRANS, repeat=2):
                word = (f,) + inside + (g,)
                if any(a == b and a in TRANS for a, b in zip(word, word[1:])):
                    continue
                law = [int(i == fixed(f)) for i in range(3)]
                for p in inside:
                    update = law.copy()
                    for i, mass in enumerate(law):
                        update[p[i]] += mass
                    law = update
                require(2 * law[fixed(g)] <= 1 << length, "pair interior probability")
                count += 1
    return count


def check_reflection():
    # Finite test of the decoding mechanism, with no small-bias claim.
    def decode(tape):
        state = 0
        for j in range(12):
            if (tape >> j) & 1:
                state = (1 + j // 2 - state) % 3
        parity = 0
        weight = 0
        for j in reversed(range(6)):
            parity ^= ((tape >> (2 * j)) ^ (tape >> (2 * j + 1))) & 1
            weight += parity
        require(state == weight % 3, "reflection suffix decoder")
        return state

    values = [decode(x) for x in range(4096)]
    encoded = []
    for z in (0, 7, 56, 63):
        changes = z ^ (z >> 1)
        for r in range(64):
            x = sum(
                (((r >> i) & 1) + 2 * (((changes ^ r) >> i) & 1)) << (2 * i)
                for i in range(6)
            )
            encoded.append(x)
    require(all(values[x ^ y] == 0 for x in encoded for y in encoded), "XOR decoder")
    require(values.count(0) == 22 * 64, "fair reflection count")
    return len(encoded) ** 2


def check_bridges():
    # Boundary resets at either end. Each interior step either supplies
    # a pure choice, an optional reset, or a compulsory choice of resets.
    count = 0
    restricted = 0
    for k in range(850):
        start, end = RANK2[k % 18], RANK2[(k // 18) % 18]
        layers = []
        for j in range(4):
            r = (k * 37 + j * 41 + k // (3**j)) % 101
            if r % 3 == 0:
                layer = (ID3, S3[1 + (r % 5)])
            elif r % 3 == 1:
                layer = (RANK2[(k + 5 * j) % 18], S3[(r + j) % 6])
            else:
                layer = (RANK2[(r + 3 * j) % 18], RANK2[(k + 7 * j) % 18])
            layers.append(layer)
        # A bit set to 1 can be a skip or an unconstrained coordinate.
        # A cube with free set m is safe if every submask keeps the pair.
        initial = tuple(sorted(set(start)))
        results = []
        for mask in range(16):
            pair = initial
            for j, layer in enumerate(layers):
                pair = later(pair, layer[(mask >> j) & 1])
            pair = later(pair, end)
            results.append(None if pair[0] == pair[1] else int(pair[0] > pair[1]))
        safe = [
            m
            for m in range(16)
            if all(results[j] is not None for j in range(16) if not (j & ~m))
        ]
        if not safe:
            continue
        restricted += int(1 < len(safe) < 16)
        for m in safe:
            y = results[0]
            for j in range(4):
                if (m >> j) & 1:
                    y ^= results[1 << j] ^ results[0]
            require(y == results[m], "affine bridge across subcubes")
            count += 1
    require(restricted > 0, "missing proper domains")
    return count


def check_combinatorics():
    count = 0
    for n in range(60):
        for d in range(1, 22):
            partial = sum((-1) ** i * comb(n, i) for i in range(d))
            require(abs(partial - int(n == 0)) <= comb(n, d), "no-flag approximation")
            if n >= d:
                require(
                    1 + sum(2**i * comb(n, i) for i in range(d))
                    <= (1 + 3**d) * comb(n, d),
                    "subset truncation",
                )
            count += 1
    for n in range(11):
        values = [((j * 31 + j * j + 13) % 17) - 8 for j in range(1 << n)]
        diffs = values.copy()
        for k in range(n):
            for j in range(1 << n):
                if j & (1 << k):
                    diffs[j] -= diffs[j ^ (1 << k)]
        require(sum(diffs) == values[-1], "full subset inversion")
    return count


ID4 = (0, 1, 2, 3)


def rare_block(k):
    """Swap the first two states exactly on the all-ones word."""
    fail = (0, 1, 0, 1)
    begin = (2, 3, 2, 3)
    cross = (0, 1, 1, 0)
    return [(fail, begin)] + [(fail, ID4)] * (k - 2) + [(fail, cross)]


def rename(program):
    names = [(0, 1, 2, 3), (3, 1, 0, 2), (2, 0, 3, 1), (1, 2, 3, 0)]
    result = []
    for j, layer in enumerate(program):
        left, right = names[j % 4], names[(j + 1) % 4]
        result.append(
            tuple(tuple(right[f[left.index(i)]] for i in range(4)) for f in layer)
        )
    return result


def excursion_weight(program, anchors):
    total = Q(0)
    n = len(program)
    for j in range(n):
        for side in (0, 1):
            counts = Counter({anchors[j][side]: 1})
            for t in range(j + 1, n + 1):
                nxt = Counter()
                for f in program[t - 1]:
                    for state, num in counts.items():
                        nxt[f[state]] += num
                total += Q(nxt[anchors[t][1 - side]], 1 << (t - j))
                for state in anchors[t]:
                    nxt.pop(state, None)
                counts = nxt
                if not counts:
                    break
    return total


def coefficient(program):
    if not program:
        return Q(1)
    matrix = [counts_from(program, v)[-1] for v in range(4)]
    return Q(
        max(sum(abs(x - y) for x, y in zip(r, s)) for r in matrix for s in matrix),
        2 << len(program),
    )


def check_budgets():
    q = Q(1, 255)
    upper = 8 * q / (1 - q)
    require(upper < Q(1, 16), "geometric budget")
    cases = 0
    for k, repeats in ((11, 1), (12, 2), (13, 4), (15, 16)):
        program = rename(rare_block(k) * repeats)
        laws = [counts_from(program, i) for i in (0, 1)]
        anchors = [
            tuple(max(range(4), key=row.__getitem__) for row in pair)
            for pair in zip(*laws)
        ]
        require(all(x != y for x, y in anchors), "distinct anchors")
        require(coefficient(program) >= Q(1023, 1024), "separation premise")
        mass = excursion_weight(program, anchors)
        require(0 < mass <= upper, "excursion sum")
        # After the first coin the waiting state and the tracking state tie.
        # Choosing the latter moves the excursion start one step forward,
        # doubling its unweighted probability on precisely that side.
        frames = [(0, 1, 2, 3), (3, 1, 0, 2), (2, 0, 3, 1), (1, 2, 3, 0)]
        skips = sum(
            anchors[t][i] == frames[t % 4][i + 2]
            for t in range(1, len(program), k)
            for i in (0, 1)
        )
        require(mass == Q(2 * repeats + skips, 1 << k), "renamed excursion weights")
        natural = [(0, 1)] * (k * repeats + 1)
        require(
            excursion_weight(rare_block(k) * repeats, natural)
            == Q(2 * repeats, 1 << k),
            "unrenamed excursion weights",
        )
        cases += 1

    # Exercise the factor ordering in the backward cut construction.
    for k in range(2, 9):
        word = rare_block(k) * 4
        original = coefficient(word)
        pieces = []
        while word:
            for j in range(len(word) - 1, -1, -1):
                if coefficient(word[j:]) <= Q(1023, 1024):
                    require(
                        coefficient(word[j + 1 :]) > Q(1023, 1024),
                        "shortest contracting suffix",
                    )
                    pieces.append(coefficient(word[j:]))
                    word = word[:j]
                    break
            else:
                break
        bound = coefficient(word)
        for factor in pieces:
            bound *= factor
        require(pieces and original <= bound, "submultiplicative cuts")
        cases += 1
    return cases


def telescope_on_tape(maps, anchors):
    """Evaluate last visits and the entire signed expansion as integer rows."""
    n = len(maps)
    actual = [None] * (n + 1)
    actual[n] = ID4
    for t in range(n - 1, -1, -1):
        actual[t] = later(maps[t], actual[t + 1])
    # Determine the first reachable distinguished state from every input,
    # using the actual tape with no rerouting.
    excursions = {}
    for j in range(n + 1):
        for start in range(4):
            v = start
            for s in range(j + 1, n + 1):
                v = maps[s - 1][v]
                if v in anchors[s]:
                    excursions[j, start] = (s, v)
                    break
    result = {}
    checked = multiple = extra = 0
    for j in range(n, -1, -1):
        for side in (0, 1):
            for start in range(4):
                if start == anchors[j][1 - side]:
                    continue
                # Compute the rerouted trajectory and flags directly.
                v = start
                flags = []
                split = Counter()
                if v != anchors[j][side]:
                    jump = excursions.get((j, v))
                    if jump and jump[1] == anchors[jump[0]][1 - side]:
                        split[jump[0]] += 1
                        extra += 1
                for t in range(j, n):
                    if v == anchors[t][side]:
                        jump = excursions.get((t, v))
                        if jump and jump[1] == anchors[jump[0]][1 - side]:
                            split[jump[0]] += 1
                    v = maps[t][v]
                    if v == anchors[t + 1][1 - side]:
                        flags.append(t + 1)
                        v = anchors[t + 1][side]
                require(split == Counter(flags), "last-visit split")
                row = [int(y == v) for y in range(4)]
                for s in split:
                    pos = result[s, 1 - side, anchors[s][1 - side]]
                    neg = result[s, side, anchors[s][side]]
                    for k in range(4):
                        row[k] += pos[k] - neg[k]
                require(
                    row == [int(y == actual[j][start]) for y in range(4)],
                    "signed excursion identity",
                )
                result[j, side, start] = row
                checked += 1
                multiple += int(len(flags) > 1)
    return checked, multiple, extra


def check_telescope():
    counts = [0, 0, 0]
    programs = [rare_block(2) * 3, rare_block(3) * 2]
    for a in range(4):
        programs.append(
            [
                (
                    tuple((i * (a + j) + 2 * j + 3) % 4 for i in range(4)),
                    tuple(((3 * i + 1) * (j + 1) + a * i * i) % 4 for i in range(4)),
                )
                for j in range(6)
            ]
        )
    for program in programs:
        frames = [(0, 1), (3, 1), (2, 0), (1, 2)]
        program = rename(program)
        anchors = [frames[t % 4] for t in range(len(program) + 1)]
        for bits in all_bits(len(program)):
            maps = [layer[x] for layer, x in zip(program, bits)]
            nums = telescope_on_tape(maps, anchors)
            for j, num in enumerate(nums):
                counts[j] += num
    require(min(counts) > 0, "missing multiple flags or initial light starts")
    return counts


def check_mask_accounting():
    # Check the sampling and collision estimates with all 2^m masks.
    count = 0
    for sizes in ((1, 1, 3), (2, 5, 1), (4, 3, 2, 1)):
        n = sum(sizes)
        for inv in (1, 2, 4, 8, 16, 32):
            reps = [min(m, max(1, inv // 8)) for m in sizes]
            counts = [0, 0, 0]
            for mask in range(1 << n):
                j = y = pairs = touch = 0
                for m, take in zip(sizes, reps):
                    amount = bin((mask >> j) & ((1 << take) - 1)).count("1")
                    y += amount
                    pairs += comb(amount, 2)
                    touch += int(bool((mask >> j) & ((1 << m) - 1)))
                    j += m
                require(touch >= y - pairs, "distinct touched units")
                weight = (inv - 1) ** (n - bin(mask).count("1"))
                for k, v in enumerate((y, pairs, touch)):
                    counts[k] += weight * v
                count += 1
            require(counts[0] == sum(reps) * inv ** (n - 1), "representative count")
            require(16 * counts[1] <= counts[0], "collision loss")
            require(16 * sum(reps) >= sum(min(inv, m) for m in sizes), "sampling rate")
    require((Q(15, 16) ** 64) * 2 <= Q(1, 16), "pair subset tail")
    return count


def check_integer_bounds():
    # Use exponents and bit lengths, never integers of size 2**(2**g).
    count = 0
    for g in [2**20, 2**20 + 1, 2**24, 2**40, 2**64, 2**100]:
        for b in list(range(1, 257)) + [2**j + 1 for j in range(8, 16)]:
            p = gen.parameters(b, g)
            h, m = p.depth, p.words
            q = 8 ** (h - 1) * factorial(h - 1)
            require(q >= 1 << (p.beta + 10) > q // (8 * (h - 1)), "minimal depth")
            require(
                h <= g and 1 << (p.beta + 10) <= (8 * (h - 1)) ** (h - 1),
                "factorial crossing implies the logarithmic depth bound",
            )
            k = p.moment
            r = 16 * (p.a + g + 20)
            require(k % 128 == 0 and k * g >= 128 * (p.a + g + 20), "moment order")
            require(8 * (64 * k).bit_length() + 1 <= g // 16, "centered moment margin")
            require(max(p.a, k, r, p.base) <= (1 << 100) * g * g, "growth envelope")
            require(p.row >= 4096 * max(k, h) and p.base > 100 * p.a, "precisions")
            require((16384 * r).bit_length() <= g // 4 - g // 8, "total weight drop")
            require((8 * p.a).bit_length() <= 5 * g // 8, "marked literal mean")
            require(p.budget >= 4 * (p.c + m + 10), "first crossing cost")
            require(p.retained >= 8 * (p.budget + p.c + 2 * m + 10), "suffix count")
            require(16 * m + 64 * (1024 * (p.budget + 1) + m) <= p.nu, "gap mass")
            d = p.truncation
            cost = 40 * (d + 2 * m + 1)
            require(
                4 * (d + 2 * m + 1) <= r and d > 91 * p.nu + p.retained + 11,
                "list size and tail",
            )
            require(
                2 * (cost + 12 * p.nu + p.retained + 10) <= p.a
                and 11 * d + cost + 128 * h + 10 < p.a,
                "price of total expansion",
            )
            # L >= 2**g. Check the weighted cost and the suffix count
            # without constructing an integer with 2**g bits.
            require(
                max(cost + 12 * p.nu + 10, p.budget + m + 2).bit_length() <= g,
                "both logarithmic costs fit within h L",
            )
            require(
                p.row - 2 >= 512 * h and p.base // 2 - 1 >= 2 * p.a + 3,
                "separate weighted and unweighted precision in (11)",
            )
            # For q=hL the summed pattern error is at most
            # 2**(-(P_0-h-1)L-1) + 2**(-(D/2-h-1)L).
            require(
                p.row >= h + 6 and p.base >= 2 * (h + 6),
                "joint sibling comparison after summing all records",
            )
            require(
                p.c // 2 > p.beta + 6
                and 5 * (4096 * (b + 8) + 1) <= 1 << (p.beta - b - 3),
                "terminal cuts",
            )
            count += 1
    return count


def check_suffix_budget():
    # Independent truth values for each successive suffix. Test every table
    # of three factors with two increments each and all seven budgets.
    checked = 0
    for table in all_bits(9):
        rows = [table[3 * i : 3 * i + 3] for i in range(3)]
        inc = [[x[0], x[1] - x[0], x[2] - x[1]] for x in rows]
        target = prod(x[-1] for x in rows)
        for cap in range(7):
            direct = sum(
                prod(inc[i][j] for i, j in enumerate(idx))
                for idx in product(range(3), repeat=3)
                if sum(idx) <= cap
            )
            remainder = count = upper = 0
            for i in range(3):
                for idx in product(range(3), repeat=i):
                    j = cap - sum(idx) + 1
                    if not 1 <= j <= 2:
                        continue
                    count += 1
                    lead = prod(inc[t][v] for t, v in enumerate(idx))
                    middle = rows[i][-1] - rows[i][j - 1]
                    tail = prod(x[-1] for x in rows[i + 1 :])
                    remainder += lead * middle * tail
                    # A necessary condition: readout can change on extending.
                    upper += int(
                        all(
                            v == 0 or len(set(rows[t][v - 1 :])) > 1
                            for t, v in enumerate(idx + (j,))
                        )
                    )
            require(target == direct + remainder, "first-crossing suffix identity")
            require(
                abs(remainder) <= upper and count <= comb(cap + 3, 2),
                "majorant and crossing count",
            )
            checked += 1
    return checked


def check_untouched_literals():
    # Coordinates 0,1 are prescribed, 2 carries H, 3,4 are toggles.
    # Compute the exact L1 discrepancy for a test selected separately at
    # each baseline, including after the nonuniform approximation to X.
    size = 32

    def parity(val):
        return bin(val).count("1") % 2

    checked = 0
    for row in [range(size), range(1, size), range(3, size)]:
        bias = max(
            abs(Q(sum((-1) ** parity(z & i) for z in row), len(row)))
            for i in range(1, size)
        )
        for source in [range(size), range(1, size)]:
            delta = Q(size - len(source), size)
            for mask in range(24, 32):
                u0 = Q(1, 2 ** (2 - bin(mask & 3).count("1")))
                for pattern in range(4):
                    for h in range(4):
                        loss = 0
                        for y in source:
                            masses = [0] * 4
                            for z in row:
                                x = y ^ (mask & z)
                                if x & 3 == pattern and (h >> ((x >> 2) & 1)) & 1:
                                    masses[z >> 3] += 1
                            total = sum(masses)
                            loss += sum(abs(4 * t - total) for t in masses)
                            if (y ^ pattern) & 3 & ~mask:
                                require(total == 0, "unmarked literal support")
                        lhs = Q(loss, 4 * len(source) * len(row))
                        require(
                            lhs * lhs <= 16 * (u0 + delta) * (u0 * bias * bias + delta),
                            "weighted mixed comparison",
                        )
                        checked += 1
    return checked


def check_factorial_tail():
    checked = 0
    # Exhaust all tape types of identical switch blocks, then count the
    # actual signed continuations for each ordered list of flags.
    for m in range(1, 7):
        size = 12 + (m - 1).bit_length()
        for depth in range(1, m + 1):
            total = 0
            for hits in all_bits(m):
                wt = (2**size - 1) ** (m - sum(hits))
                possible = [i for i, bit in enumerate(hits) if bit]
                for flags in combinations(possible, depth):
                    count = 0
                    for choices in all_bits(depth):
                        count += int(
                            (sum(choices) + sum(hits[flags[-1] + 1 :])) % 2 == 0
                        )
                    require(count == 2 ** (depth - 1), "signed branches at last flag")
                    total += count * wt
            mass = Q(total, 1 << (size * m))
            u = Q(1, 1 << size)
            require(
                mass == 2 ** (depth - 1) * comb(m, depth) * u**depth, "absolute tail"
            )
            W = 2 * m * u
            require(
                mass <= 2**depth * (1 + W) * W ** (depth - 1) / factorial(depth - 1),
                "chronological factorial",
            )
            if m & (m - 1) == 0 and 2 * depth <= m:
                require(
                    mass >= Q(1, 2 ** (12 * depth + 1) * factorial(depth)),
                    "matching factorial example",
                )
            checked += 1
    return checked


def check_entropy_edges():
    # Exponentiate Shannon inequalities for integer masses. Zero weights
    # use the convention 0**0 = 1. This is exact, including equality cases.
    count = 0
    for weights in product(range(3), repeat=8):
        n = sum(weights)
        if n == 0:
            continue
        oriented = sum(
            min(w, weights[x ^ (1 << j)])
            for x, w in enumerate(weights)
            for j in range(3)
        )
        require(
            (1 << oriented) * prod(w**w for w in weights) <= n**n,
            "weighted one-coordinate edges",
        )
        heavier = sum(
            w
            for x, w in enumerate(weights)
            for j in range(3)
            if weights[x ^ (1 << j)] >= w
        )
        require(heavier <= oriented, "list of heavier neighbors")
        count += 1
    # Check the sibling conditioning inequality with three children of two
    # bits each. Use the maximal detected opposite-answer masses in each fiber.
    for test in [
        range(64),
        range(0, 64, 3),
        [0, 0, 1, 3, 6, 9, 15, 15, 27, 30, 54, 63],
    ]:
        for forms in product((1, 2, 3), repeat=3):

            def record(x, forms=forms):
                return sum(
                    (bin((x >> (2 * j)) & a).count("1") % 2) << j
                    for j, a in enumerate(forms)
                )

            for j in range(3):
                joint = Counter(((x >> (2 * j)) & 3, record(x)) for x in test)
                marg = Counter((x >> (2 * j)) & 3 for x in test)
                upper = sum(
                    min(n, joint[v, z ^ (1 << i)])
                    for (v, z), n in joint.items()
                    for i in range(3)
                )
                require(
                    (1 << upper) * prod(n**n for n in joint.values())
                    <= prod(n**n for n in marg.values()),
                    "sibling fiber entropy",
                )
                count += 1
    return count


def check_tree_quantifiers():
    """Maximize the mass in (26) exactly for small laws, with a fresh matching per query."""
    def maximum(tapes, target, forms):
        # Equal-mass atoms on two sides. Unit-capacity augmenting paths
        # compute the optimum even for fractional couplings by integrality.
        # Bits outside this node are ignored, giving its marginal law.
        edges = []
        for x in tapes:
            row = []
            for k, y in enumerate(tapes):
                change = x ^ y
                z = change & target
                if z and not z & (z - 1) and all(
                    bin(change & form).count("1") % 2 == 0 for form in forms
                ):
                    row.append(k)
            edges.append(row)
        owner = {}

        def augment(i, seen):
            for k in edges[i]:
                if k in seen:
                    continue
                seen.add(k)
                if k not in owner or augment(owner[k], seen):
                    owner[k] = i
                    return True
            return False

        for i in range(len(tapes)):
            augment(i, set())
        return Q(len(owner), len(tapes))

    # The complete binary tree on four positions. Enumerate all 16
    # subcubes through zero, every internal node, child and nonzero form.
    checked = 0
    for free in range(16):
        tapes = [x for x in range(16) if x & ~free == 0]
        passed = []
        for start, width in ((0, 2), (0, 1), (2, 1)):
            children = []
            for i in range(2):
                target = ((1 << width) - 1) << (start + i * width)
                masses = []
                for form in range(1, 1 << width):
                    sibling = form << (start + (1 - i) * width)
                    mass = maximum(tapes, target, [sibling])
                    require(mass == int(bool(free & target)), "subcube flip capacity")
                    masses.append(mass)
                    checked += 1
                children.append(min(masses) >= Q(1, 2))
            passed.append(children)
        require(all(map(all, passed)) == (free == 15), "one law for the whole tree")
        if free == 1:
            require(passed[0] == [True, False], "one fair bit suffices locally")
        if free == 5:
            require(all(passed[0]) and not any(map(all, passed[1:])),
                    "one fair bit per child suffices only at the root")

    # The target bit is 1 iff the two sibling bits are both zero.
    # Each form permits a half-mass matching, with a different partner
    # for 00. Requiring a common matching for all forms would fail.
    tapes = (1, 4, 8, 12)
    forms = (4, 8, 12)
    for form in forms:
        require(maximum(tapes, 3, [form]) == Q(1, 2), "form-dependent half mass")
        checked += 1
    require(maximum(tapes, 3, forms) == 0, "no common matching required")
    checked += 1
    for form, want in zip(forms, (0, 1, 0)):
        require(maximum((0, 5), 3, [form]) == want, "one favorable parity is insufficient")
        checked += 1
    return checked


def check_scalar_program():
    """Run actual four-state tables for a prescribed record and residue."""
    def program(child, forms, record, residue, length):
        for j in range(3):
            modulus = 3 if j == child else 2
            desired = residue if j == child else record[j]
            for k in range(length):
                layer = []
                for bit in (0, 1):
                    change = bit if j == child else bit & (forms[j] >> k)
                    step = [3] * 4  # state 3 absorbs all failures
                    for state in range(modulus):
                        new = (state + change) % modulus
                        if k + 1 == length:
                            new = 0 if new == desired else 3
                        step[state] = new
                    layer.append(tuple(step))
                yield tuple(layer)

    checked = 0
    for length in (1, 2):
        for child in range(3):
            others = [j for j in range(3) if j != child]
            for pair in product(range(1, 1 << length), repeat=2):
                forms = dict(zip(others, pair))
                for answers, residue in product(all_bits(2), range(3)):
                    record = dict(zip(others, answers))
                    steps = list(program(child, forms, record, residue, length))
                    for x in range(1 << (3 * length)):
                        pieces = [(x >> (length * j)) % (1 << length) for j in range(3)]
                        expected = bin(pieces[child]).count("1") % 3 == residue and all(
                            bin(pieces[j] & forms[j]).count("1") % 2 == record[j]
                            for j in others
                        )
                        state = 0
                        for i, layer in enumerate(steps):
                            state = layer[(x >> i) & 1][state]
                        require(state == (0 if expected else 3), "scalar parity and residue")
                        checked += 1
    return checked


def check_joint_replacement():
    """Compare actual and ideal records on one common success experiment."""
    checked = 0
    for q in (2, 3, 4):
        # One bit per child. Y is uniform, the first sibling toggle is R.
        # The target toggle agrees with R with probability p. The ideal
        # replaces just the target, keeping Y and the actual sibling record.
        for p in (Q(1, 2), Q(17, 32), Q(3, 4)):
            success = Q(3, 4)
            actual, ideal = Counter(), Counter()
            final, replaced = Counter(), Counter()
            for y, r, u in product(range(1 << q), range(2), range(2)):
                a = (y >> 1) ^ r
                tape = (a << 1) | ((y & 1) ^ u)
                mass = success / (2 << q)
                weight = mass * (p if u == r else 1 - p)
                actual[y, a, u] += weight
                ideal[y, a, u] += mass / 2
                final[tape] += weight
                replaced[tape] += mass / 2
            require(final == replaced and len(final) == 1 << q, "identical tape laws")
            require(sum(actual.values()) == sum(ideal.values()) == success, "same success")
            costs = Counter()
            witness = overlap = 0
            for (y, a, u), prob in actual.items():
                gap = prob - ideal[y, a, u]
                costs[a] += abs(gap)  # supremum over tests of modulus at most one
                witness += gap * (u == ((a ^ (y >> 1)) & 1))
                overlap += min(prob, actual[y, a, 1 - u])
            tv = sum(costs.values()) / 2
            require(tv == witness == success * (p - Q(1, 2)), "exposed baseline witness")
            require(overlap == success - 2 * tv, "exact flip overlap")
            if p == Q(17, 32):
                eta, additive = Q(1, 32), Q(1, 1 << (q + 4))
                patterns = 1 << (q - 1)
                require(len(costs) == patterns and
                        max(costs.values()) <= eta / patterns + additive,
                        "per-pattern joint guarantee")
                xi = eta + patterns * additive
                require(tv <= xi and overlap >= success - 2 * xi == Q(5, 8),
                        "joint guarantee implies half-mass subcoupling")
            checked += 1
    return checked


def check_flip_lift():
    # Lift the overlap on exposed records to a subcoupling on full tapes.
    # Three children, two bits each. Four copies of each mass unit clear
    # all denominators in the ideal conditional distribution.
    count = 0
    for i in range(3):
        siblings = [j for j in range(3) if j != i]
        for forms in product((1, 2, 3), repeat=2):
            for mask in (1, 2, 3):
                marked = mask << (2 * i)
                flip = marked & -marked
                child = 3 << (2 * i)
                for noise in (0, 1, 2):
                    fibers = {}
                    tape = Counter()
                    for label, x in product(range(3), range(64)):
                        mass = 4 * (1 + (x * 7 + label) % (noise + 1))
                        tape[x] += mass
                        if label == 2:  # A discarded part of the actual law.
                            continue
                        record = tuple(
                            bin((x >> (2 * j)) & a).count("1") % 2
                            for j, a in zip(siblings, forms)
                        )
                        key = (label, x & (child ^ marked), record)
                        row = fibers.setdefault(key, {})
                        row.setdefault(x & marked, []).extend([x] * mass)
                    left, right = Counter(), Counter()
                    success = twice_tv = 0
                    for row in fibers.values():
                        mass = sum(map(len, row.values()))
                        success += mass
                        ideal, rem = divmod(mass, 1 << bin(mask).count("1"))
                        require(rem == 0, "integer fair masses")
                        for u in range(4):
                            if u & ~mask:
                                continue
                            z = u << (2 * i)
                            xs, ys = row.get(z, []), row.get(z ^ flip, [])
                            twice_tv += abs(len(xs) - ideal)
                            for x, y in zip(xs, ys):
                                require((x ^ y) & child == flip, "one child bit")
                                require(
                                    all(
                                        bin(((x ^ y) >> (2 * j)) & a).count("1") % 2
                                        == 0
                                        for j, a in zip(siblings, forms)
                                    ),
                                    "unchanged sibling answers",
                                )
                                left[x] += 1
                                right[y] += 1
                    require(not (left - tape) and not (right - tape), "marginal bounds")
                    paired = sum(left.values())
                    require(paired >= success - twice_tv, "flip overlap")
                    if not noise:
                        require(paired == success and not twice_tv, "exact flip")
                    count += 1
    return count


def check_counter():
    count = 0
    # Counts in the three residue classes represent a + b*w + c*w**2.
    # The squared modulus of this unnormalized sum is exactly one.
    for m in range(1, 13):
        for k in range(m + 1):
            v = [0, 0, 0]
            for bits in all_bits(k):
                v[(sum(bits) + m - k) % 3] += 1
            a, b, c = v
            require(a * a + b * b + c * c - a * b - b * c - c * a == 1, "counter norm")
            if m % 2 == 0:
                left = list(combinations(range(m), m // 2))
                remaining = sum(k - sum(i < k for i in subset) for subset in left)
                require(
                    2 * remaining == k * len(left), "mean entropy drop on a subcube"
                )
            count += 1
    return count


def check_counter_spectrum():
    # Direct signed counts grouped by support size, independently of the
    # roots-of-unity calculation in Section 9.2.
    for m, expected in ((6, Q(5, 2)), (12, Q(461, 32)), (18, Q(11747, 128))):
        total = 0
        for k in range(m + 1):
            signed = sum(
                (-1) ** i * comb(k, i) * comb(m - k, j)
                for i in range(k + 1) for j in range(m - k + 1)
                if (i + j) % 3 == 0
            )
            if not k:
                require(3 * signed == (1 << m) + 2, "residue density")
            elif k % 2:
                require(signed == 0, "odd Walsh level")
            else:
                require(3 * signed == 2 * (-3) ** (k // 2), "even Walsh level")
            total += comb(m, k) * abs(signed)
        require(Q(total, 1 << m) == expected, "rare transition Walsh norm")
    return 3


def check_list_charges():
    # A small cylinder model for Section 5.4. Each pair is (fixed bits,
    # endpoint positions). Include overlapping and incompatible demands.
    candidates = [
        ({0: 1}, (1,)),
        ({0: 1, 2: 0}, (1, 3)),
        ({2: 1}, (3,)),
        ({4: 0}, (1, 3)),
        ({}, (0, 4)),
    ]
    n = 5
    size = 1 << n
    counts = [
        sum(all((x >> i) & 1 == b for i, b in fixed.items())
            for fixed, _ in candidates)
        for x in range(size)
    ]
    for d in range(1, len(candidates) + 2):
        weighted = unweighted = 0
        for j in range(d):
            for group in combinations(candidates, j):
                forced, ends = {}, set()
                possible = True
                for fixed, labels in group:
                    ends.update(labels)
                    for i, b in fixed.items():
                        if forced.setdefault(i, b) != b:
                            possible = False
                if not possible:
                    continue
                # Enumerate the disjoint endpoint cylinders, including
                # shared labels and endpoints fixed by a different gap.
                partition = Counter()
                for x in range(size):
                    if all((x >> i) & 1 == b for i, b in forced.items()):
                        partition[tuple((x >> i) & 1 for i in sorted(ends))] += 1
                require(sum(partition.values()) == 1 << (n - len(forced)),
                        "endpoint masses sum to the list mass")
                require(len(partition) <= 4**j, "two endpoints per candidate")
                for atoms in partition.values():
                    require(atoms == 1 << (n - len(ends.union(forced))),
                            "literal probability counts distinct coordinates")
                    weighted += (1 << j) * Q(atoms, size)
                    unweighted += 1 << j
        exact = Q(sum(sum((1 << j) * comb(k, j) for j in range(d))
                      for k in counts), size)
        require(weighted == exact <= Q(sum(3**k for k in counts), size),
                "weighted list charge")
        require(unweighted <= sum(comb(len(candidates), j) * 8**j for j in range(d)),
                "unweighted list charge")
        if d > 1:
            require(unweighted > weighted, "the two additive costs differ")
    return len(candidates) + 1


def check_companion():
    """Check the public interface at a clipping boundary and every tree level."""
    require(Path(gen.__file__) == Path(__file__).resolve().with_name("generator.py"),
            "decoder must be beside this verifier")
    # At b=4 and 513 <= n <= 1024 the ordinary tree has ten levels.
    # Each increment uses t=32 since 20+ceil(log2(2*s_j)) is in [21,31].
    count = 0
    for n in (640, 641, 642, 1024):
        require(gen.seed_length(n, 4) == min(n, 641), "ordinary seed clipping")
        for level in range(10):
            # Set just the field pair (x,y)=(1,1) at this level. It
            # generates all ones. A path with a single right turn then
            # returns one exactly when it turns at the specified level.
            seed = ((1 << 32) + 1) << (1 + 64 * level)
            if n <= 641:
                # The clipping rule returns both set bits in place.
                probes = [(64 * level, 0), (1 + 64 * level, 1), (33 + 64 * level, 1)]
            else:
                probes = [(0, 0)] + [(1 << j, int(j == level)) for j in range(10)]
            for i, want in probes:
                require(gen.output_bit(n, 4, seed, i) == want, "one active tree label")
                count += 1
    for n, b in ((10, 10), (641, 4), (642, 4)):
        for bad in (-1, 1 << min(n, 641)):
            try:
                gen.output_bit(n, b, bad, 0)
            except ValueError:
                count += 1
                continue
            raise AssertionError("out-of-range seed accepted")
    return count


def check_layout():
    # Check unscaled field sizes at moderate L without allocating a seed.
    # The public decoder deliberately uses the fallback at these values.
    def ceiling(x):
        return (x - 1).bit_length()

    def pair(m, q):
        return 2 << ceiling(q + ceiling(2 * m)) if m else 0

    for n, b in [(1 << 255, 1), ((1 << 276) + 1, 8), ((1 << 532) + 13, 123)]:
        total, sizes, t, fields = gen.sampler_layout(n, b)
        L = ceiling(2 * n)
        g = L.bit_length() - 1
        p = gen.parameters(b, g)
        require(t == 1 << ceiling((p.base + 2) * L), "indexed leaf size")
        require(len(sizes) == L and sizes[0] == 2 * t, "tree height and base")
        for a, z in zip(sizes, sizes[1:]):
            require(z - a == pair(a, p.beta + 20 + 2 * g), "increment size")
        rounds = next(x for x in range(1, L + 1) if x * x >= L)
        w = 3**8
        u = (p.base + 50) * L
        d0 = 32 * u
        q = (d0 + 3) * L
        log_two_p = 20 * (w + 1) + ceiling(8 * w * (q + 2) ** (3 * w))
        cx = 1 + ceiling(w + 1) + ceiling(d0 + 1) + d0 * log_two_p
        width = pair(n, 400 * u + 4 * cx)
        v = 256 * (p.base + 50) * rounds + 2
        fill = pair(n, 100 * u + 4 * 2**20 * u * (v + ceiling(100 * u)))
        require(fields == (L, g, p.row, rounds, width, fill), "restriction dimensions")
        levels = (L + g // 8 - 1) // (g // 8)
        bits = 2 * rounds * width + fill + sizes[-1]
        for j in range(1, levels + 1):
            ell = max(0, L - j * (g // 8))
            bits += pair(n * ell, p.row * L) + pair(n, p.row * L)
        require(bits == total, "total field length")
    return 3


def check_decoder():
    # Direct multiplication in the tower with four schoolbook coefficients.
    @lru_cache(maxsize=8192)
    def mul(a, b, t):
        if t == 1:
            return a & b
        d = t // 2
        a1, a0 = divmod(a, 1 << d)
        b1, b0 = divmod(b, 1 << d)
        y = mul(a1, b1, d)
        return ((mul(a1, b0, d) ^ mul(a0, b1, d) ^ y) << d) | (
            mul(a0, b0, d) ^ mul(y, 1 << (d - 1), d)
        )

    def field(pair, t, index):
        b, a = divmod(pair, 1 << t)
        v = 1
        for digit in bin(index)[2:]:
            v = mul(v, v, t)
            if digit == "1":
                v = mul(v, a, t)
        return bin(b & v).count("1") % 2

    def stream(pair, t, length):
        return sum(field(pair, t, j + 1) << j for j in range(length))

    def tree(seed, sizes, t, coord, level):
        if level == 0:
            return field(seed, t, coord + 1) if t else seed
        tag, left = divmod(seed, 1 << sizes[level - 1])
        if coord & (1 << (level - 1)):
            degree = (sizes[level] - sizes[level - 1]) // 2
            left ^= stream(tag, degree, sizes[level - 1])
        return tree(left, sizes, t, coord, level - 1)

    rng = Random(170319)
    count = 0
    for t in [1, 2, 4, 8, 16, 32]:
        for _ in range(32):
            a, b = rng.getrandbits(t), rng.getrandbits(t)
            require(gen.multiply(a, b, t) == mul(a, b, t), "tower multiplication")
            count += 1
    for n in range(1, 11):
        for seed in range(1 << n):
            require(gen.seed_length(n, 3) == n, "small direct branch")
            require(
                sum(gen.output_bit(n, 3, seed, j) << j for j in range(n)) == seed,
                "direct bit order",
            )
            count += 1
    n = 1024
    bits, sizes, t, mode = gen.layout(n, 4)
    require(bits < n and mode is None and t == 0, "ordinary tree branch")
    seed = rng.getrandbits(bits)
    for i in [0, 1, 3, 7, 31, 256, 341, 512, 700, 1023]:
        require(
            gen.output_bit(n, 4, seed, i) == tree(seed, sizes, t, i, len(sizes) - 1),
            "ordinary tree bit",
        )
        count += 1
    for i in [-1, n]:
        try:
            gen.output_bit(n, 4, seed, i)
        except IndexError:
            continue
        raise AssertionError("an invalid coordinate was accepted")
    # Explicitly exercise all the fields of the decoder with a small layout.
    # These small degrees are for decoder equivalence, not a PRG experiment.
    n, L, g, t = 7, 4, 8, 4
    sizes = gen.tree_sizes(3, 1, t)
    fields = list(gen.mask_fields(n, L, g, 1))
    require([part[0] for part in fields] == [3, 2, 1, 0], "mask order")
    width, fill = 8, 16
    bits = 4 * width + fill + sum(a + b for _, a, b in fields) + sizes[-1]
    plan = bits, sizes, t, (L, g, 1, 2, width, fill)
    branches = set()
    for _ in range(16):
        seed = unparsed = rng.getrandbits(bits)

        def take(k):
            nonlocal unparsed
            unparsed, part = divmod(unparsed, 1 << k)
            return part

        pairs = [
            (stream(take(width), width // 2, n), stream(take(width), width // 2, n))
            for _ in range(2)
        ]
        tape = stream(take(fill), fill // 2, n)
        for j in range(n):
            branches.add(
                next((k for k, (f, a) in enumerate(pairs) if not f & (1 << j)), 2)
            )
        for f, a in reversed(pairs):
            tape = (f & tape) | (~f & a)
        for l, ms, rs in fields:
            marks = stream(take(ms), ms // 2, n * l) if l else 0
            toggles = stream(take(rs), rs // 2, n)
            for j in range(n):
                if not ((marks >> (l * j)) & ((1 << l) - 1)):
                    tape ^= toggles & (1 << j)
        for j in range(n):
            bit = ((tape >> j) & 1) ^ tree(unparsed, sizes, t, j, len(sizes) - 1)
            require(bit == gen._decode(n, seed, j, plan), "reduced sampler layout")
            count += 1
    require(branches == {0, 1, 2}, "missing restriction/fill path")
    return count


def check_stopped_fourier():
    # Expand a matrix product to its second signed factor, and compare
    # with direct summation over all free completions. One-hot row
    # numerators are scaled by a power of two per step in both methods.
    program = rare_block(3) + [
        ((1, 2, 3, 0), (2, 2, 1, 0)),
        ((1, 3, 0, 1), (2, 1, 2, 0)),
    ]
    n = len(program)
    checks = 0
    for choice in product((-1, 0, 1), repeat=n):
        table = {(0, 0): 1}
        for mark, layer in zip(choice, program):
            nxt = Counter()
            for (degree, v), mass in table.items():
                if degree == 2 and mark >= 0:
                    nxt[degree, layer[mark][v]] += 2 * mass
                    continue
                for bit, f in enumerate(layer):
                    nxt[degree, f[v]] += mass
                    if degree < 2 and mark >= 0:
                        nxt[degree + 1, f[v]] += mass * (-1) ** (bit + mark)
            table = nxt
        direct = Counter()
        for x in all_bits(n):
            v = 0
            for i, mark in enumerate(choice):
                v = program[i][x[i] if mark < 0 else mark][v]
            direct[v] += 1
        for v in range(4):
            require(
                direct[v] == sum(table[j, v] for j in range(3)), "stopped Fourier row"
            )
        checks += 1
    return checks


def check_marker_lists():
    # Compute minimal dangerous intervals from the maps themselves.
    # Then test the cylinder description of exceptional gaps on all tapes.
    words = 0
    nontrivial = 0
    for sample in range(60):
        layers = []
        for j in range(6):
            i = (37 * sample + 17 * j + sample // (j + 1)) % 101
            if i % 7 == 0:
                layer = (S3[i % 6], S3[(i + 2) % 6])
            elif i % 7 == 1:
                layer = (RANK2[i % 18], RANK2[(i + 1) % 18])
            elif i % 7 == 2:
                layer = ((0, 0, 0), ID3)
            else:
                layer = (RANK2[i % 18], S3[(i + 2) % 6])
            layers.append(layer)
        slots = [i for i, l in enumerate(layers) if any(p not in S3 for p in l)]
        danger = set()
        for i in slots:
            if any(len(set(f)) == 1 for f in layers[i]):
                danger.add((i, i))
            for j in slots:
                if j <= i:
                    continue
                possible = {f for f in layers[i] if len(set(f)) == 2}
                for a in range(i + 1, j):
                    possible = {
                        later(f, g) for f in possible for g in layers[a] if g in S3
                    }
                if any(
                    len(set(later(f, g))) == 1
                    for f in possible
                    for g in layers[j]
                    if len(set(g)) == 2
                ):
                    danger.add((i, j))
        markers = {
            (i, j)
            for i, j in danger
            if not any(i <= a <= b <= j and (a, b) != (i, j) for a, b in danger)
        }
        for cut in range(6):
            require(sum(i <= cut < j for i, j in markers) <= 3, "marker crossing")
        possible_gaps = set()
        hits = Counter()
        for x in all_bits(6):
            maps = [layer[b] for layer, b in zip(layers, x)]
            resets = [-1] + [i for i in slots if maps[i] not in S3] + [6]
            actual = {
                (i, j)
                for i, j in zip(resets, resets[1:])
                if i == -1 or j == 6 or any(i <= a <= b <= j for a, b in markers)
            }
            by_cylinders = {
                (i, j)
                for i in [-1] + slots
                for j in slots + [6]
                if i < j
                and (i == -1 or j == 6 or any(i <= a <= b <= j for a, b in markers))
                and (i < 0 or maps[i] not in S3)
                and (j == 6 or maps[j] not in S3)
                and all(maps[l] in S3 for l in range(i + 1, j))
            }
            require(actual == by_cylinders, "gap cylinder")
            possible_gaps.update(actual)
            for i, j in markers:
                out = ID3
                for f in maps[i : j + 1]:
                    out = later(out, f)
                if len(set(out)) == 1:
                    hits[i, j] += 1

        def weight(i, j, slots=slots):
            return Q(1, 1 << sum(i < s < j for s in slots))

        for i, j in markers:
            require(Q(hits[i, j], 64) >= weight(i, j) / 16, "marker probability")
            nontrivial += int(i < j)
        mass = sum(weight(i, j) for i, j in markers)
        require(
            sum(weight(i, j) for i, j in possible_gaps) <= 4 + 32 * mass,
            "marker mass charge",
        )
        words += 64
    require(nontrivial > 0, "missing two-ended markers")
    return words


def check_block_marginals():
    """Compare the two switch laws to all vertices of the finite moment problem."""
    cases = 0
    for n, size in ((2, 4), (4, 8), (6, 8), (8, 16), (8, 32768)):
        u = Q(1, size)
        counts = range(n + 1)
        fair = [comb(n, j) * u**j * (1 - u)**(n - j) for j in counts]

        def mass(a, d, j):
            return u**j * sum(comb(a - j, i) * (-u)**i for i in range(d - j + 1))

        for k in range(1, n // 2 + 1):
            first = [mass(n, k, j) for j in counts]
            second = [(1 - u) * mass(n - 1, k - 1, j) for j in range(n)] + [u**k]
            endpoints = []
            for law in (first, second):
                require(min(law) >= 0, "nonnegative switch masses")
                for j in range(k + 1):
                    total = sum(comb(n - j, i - j) * law[i] for i in range(j, n + 1))
                    require(total == u**j, "switch containment probability")
                endpoints.append(sum(comb(n, j) * law[j] for j in counts if j % 2))
            rho = sum(Q(k * comb(n - k, i) * (-2)**i * factorial(k - 1) * factorial(i),
                        factorial(k + i)) for i in range(n - k + 1))
            require(abs(endpoints[1] - endpoints[0]) ==
                    2**(k - 1) * comb(n, k) * u**k * (1 - rho), "parity diameter")
            # Each vertex has at most k+1 atoms. Lagrange interpolation
            # recovers their weights from the first k moments of the binomial.
            odds = []
            for support in combinations(counts, k + 1):
                weights = []
                for a in support:
                    roots = [b for b in support if b != a]
                    num = sum(fair[j] * prod(j - b for b in roots) for j in counts)
                    weights.append(num / prod(a - b for b in roots))
                if min(weights) >= 0:
                    odds.append(sum(w for j, w in zip(support, weights) if j % 2))
            require(sorted(endpoints) == [min(odds), max(odds)], "moment vertices")
            cases += 1
    return cases


def check_visible_seed():
    """Section 12.3 at field dimension four, with three inner seed bits."""
    def multiply(a, b):
        # Polynomial basis modulo X^4 + X + 1.
        result = 0
        while b:
            if b & 1:
                result ^= a
            b >>= 1
            a <<= 1
            if a & 16:
                a ^= 19
        return result

    def parity(x):
        return bin(x).count("1") % 2

    def label(x):
        a, b, c, d = ((x >> k) & 15 for k in (0, 4, 8, 12))
        u, v = multiply(a, b), multiply(c, d)
        c1 = (u >> 3) ^ parity(x >> 8)
        c2 = (v & 1) ^ parity(x & 255)
        return (u & 7) | (c1 << 3) | (c2 << 4)

    labels = [label(x) for x in range(1 << 16)]
    edges = 0
    for i in range(16):
        for x, z in enumerate(labels):
            if not x & (1 << i):
                require((z ^ labels[x ^ (1 << i)]) & (16 if i < 8 else 8),
                        "cross check on a visible seed bit")
                edges += 1
    # Select a product with nonzero coefficient. Fixing the other
    # pair only contributes a constant sign.
    for mask in range(1, 32):
        offset = 0 if mask & 15 else 8
        rows = [sum(parity(mask & labels[(a | (b << 4)) << offset]) << b
                    for b in range(16)) for a in range(16)]
        for x, y in combinations(rows, 2):
            require(bin(x ^ y).count("1") == 8, "bilinear sign rows")
    return edges


def main():
    checks = (
        ("bundled decoder, seed clipping and single-label paths", check_companion),
        ("direct, ordinary tree and reduced sampler decoder", check_decoder),
        ("unscaled field sizes below the asymptotic cutoff", check_layout),
        ("untouched literals and conditional toggles", check_untouched_literals),
        ("weighted and unweighted list charges", check_list_charges),
        ("shared suffix budget identities", check_suffix_budget),
        ("factorial remainder and switch examples", check_factorial_tail),
        ("weighted edges and conditional parity fibers", check_entropy_edges),
        ("tree quantifiers and form-dependent matchings", check_tree_quantifiers),
        ("four-state scalar record and residue tests", check_scalar_program),
        ("scalar equality, joint replacement and flip mass", check_joint_replacement),
        ("sibling-preserving subcouplings", check_flip_lift),
        ("modulo-three norm and half-set loss", check_counter),
        ("counter Walsh norms for the width-four path", check_counter_spectrum),
        ("indexed leaf parities", check_leaf_polynomial),
        ("stopped Fourier restrictions", check_stopped_fourier),
        ("marker and gap tapes", check_marker_lists),
        ("mixed Walsh comparisons", check_convolution),
        ("permutation interiors", check_group),
        ("reflection XOR pairs", check_reflection),
        ("affine bridge evaluations", check_bridges),
        ("truncation cases", check_combinatorics),
        ("mask configurations", check_mask_accounting),
        ("excursion budgets and cuts", check_budgets),
        ("telescope rows, multiple flags, light starts with a flag", check_telescope),
        ("integer parameter checks", check_integer_bounds),
        ("visible seed edges and bilinear sign rows", check_visible_seed),
        ("block marginals and extremal parity probabilities", check_block_marginals),
    )
    for name, check in checks:
        print("PASS", name, check())
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
