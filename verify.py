#!/usr/bin/env python3
"""Deterministic finite checks for the ordered width-four construction.

This file runs standalone with Python's standard library. Small exact examples
test algebraic identities and the accounting behind the probability bounds.
They do not prove asymptotic estimates by extrapolation.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb


def require(ok, message):
    if not ok:
        raise AssertionError(message)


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
    signs = [[(-1)**bin(i & j).count("1") for j in range(size)]
             for i in range(size)]
    count = 0
    for row in (list(range(size)), list(range(1, size)), [0, 3, 5, 8, 9, 15, 1]):
        m = len(row)
        bias = max(abs(sum(signs[i][z] for z in row)) for i in range(1, size))
        for support in range(16):
            event = [int((support >> (x & 3)) & 1) for x in range(size)]
            means = [sum(event[x ^ z] for z in row) for x in range(size)]
            cross = sum(event[x ^ y] * event[x ^ z]
                        for x in range(size) for y in row for z in row)
            require(cross == sum(a*a for a in means), "two-shift mean")
            require(size * cross - (sum(event)*m)**2 <= size*bias*bias*sum(event),
                    "relative variance")
            for mask in range(size):
                for outside in (4, 8, 12):
                    values = [sum(signs[outside][z]*event[x ^ (mask & z)] for z in row)
                              for x in range(size)]
                    require(sum(v*v for v in values) <= bias*bias*sum(event),
                            "mixed character estimate")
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
        return e*f, (a*f+u) % 3, (b*f+v) % 3

    def projection(x, u, v):
        e, a, b = x
        return tuple((e*i + a*u + b*v) % 3 for i in range(3))

    pairs = list(product((1, -1), range(3), range(3)))
    for x, y in product(pairs, repeat=2):
        for u, v in product(range(3), repeat=2):
            require(projection(pair_mul(x, y), u, v) ==
                    later(projection(x, u, v), projection(y, u, v)),
                    "common-sign projection")
    # Each matrix is scaled by 6 on the zero-sum plane in R^3.
    def signed(f, sig):
        return [[3*(int(i == j)+sig*int(f[j] == i)) - (1+sig)
                 for j in range(3)] for i in range(3)]

    for f in S3:
        if f == ID3 or f in TRANS:
            continue
        for sig in (-1, 1):
            q = signed(f, sig)
            for i, j in product(range(3), repeat=2):
                require(sum(row[i]*row[j] for row in q) ==
                        (3 if sig == 1 else 9)*(3*int(i == j)-1), "cycle norm")
    for f, g, p, s, t in product(TRANS, TRANS, S3, (-1, 1), (-1, 1)):
        a, b = signed(f, s), signed(g, t)
        norm_sq = sum(sum(b[i][p[k]]*a[k][j] for k in range(3))**2
                      for i, j in product(range(3), repeat=2))
        aligned = p[fixed(f)] == fixed(g)
        require(norm_sq <= 6**4, "projection bound")
        if not aligned:
            require(4*norm_sq <= 3*6**4, "unaligned pair bound")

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
                require(2*law[fixed(g)] <= 1 << length, "pair interior probability")
                count += 1
    return count


def check_reflection():
    # Finite test of the decoding mechanism, with no small-bias claim.
    def decode(tape):
        state = 0
        for j in range(12):
            if (tape >> j) & 1:
                state = (1+j//2-state) % 3
        parity = 0
        weight = 0
        for j in reversed(range(6)):
            parity ^= ((tape >> (2*j)) ^ (tape >> (2*j+1))) & 1
            weight += parity
        require(state == weight % 3, "reflection suffix decoder")
        return state

    values = [decode(x) for x in range(4096)]
    encoded = []
    for z in (0, 7, 56, 63):
        changes = z ^ (z >> 1)
        for r in range(64):
            x = sum((((r >> i) & 1) + 2*(((changes ^ r) >> i) & 1)) << (2*i)
                    for i in range(6))
            encoded.append(x)
    require(all(values[x ^ y] == 0 for x in encoded for y in encoded), "XOR decoder")
    require(values.count(0) == 22*64, "fair reflection count")
    return len(encoded)**2


def check_bridges():
    # Boundary resets at either end. Each interior step either supplies
    # a pure choice, an optional reset, or a compulsory choice of resets.
    count = 0
    restricted = 0
    for k in range(850):
        start, end = RANK2[k % 18], RANK2[(k // 18) % 18]
        layers = []
        for j in range(4):
            r = (k*37 + j*41 + k//(3**j)) % 101
            if r % 3 == 0:
                layer = (ID3, S3[1 + (r % 5)])
            elif r % 3 == 1:
                layer = (RANK2[(k+5*j) % 18], S3[(r+j) % 6])
            else:
                layer = (RANK2[(r+3*j) % 18], RANK2[(k+7*j) % 18])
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
        safe = [m for m in range(16)
                if all(results[j] is not None for j in range(16) if not (j & ~m))]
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
            partial = sum((-1)**i * comb(n, i) for i in range(d))
            require(abs(partial - int(n == 0)) <= comb(n, d), "no-flag approximation")
            if n >= d:
                require(1 + sum(2**i * comb(n, i) for i in range(d))
                        <= (1 + 3**d) * comb(n, d), "subset truncation")
            count += 1
    for n in range(11):
        values = [((j * 31 + j*j + 13) % 17) - 8 for j in range(1 << n)]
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
        left, right = names[j % 4], names[(j+1) % 4]
        result.append(tuple(tuple(right[f[left.index(i)]] for i in range(4))
                            for f in layer))
    return result


def excursion_weight(program, anchors):
    total = Q(0)
    n = len(program)
    for j in range(n):
        for side in (0, 1):
            counts = Counter({anchors[j][side]: 1})
            for t in range(j+1, n+1):
                nxt = Counter()
                for f in program[t-1]:
                    for state, num in counts.items():
                        nxt[f[state]] += num
                total += Q(nxt[anchors[t][1-side]], 1 << (t-j))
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
    return Q(max(sum(abs(x-y) for x, y in zip(r, s))
                 for r in matrix for s in matrix), 2 << len(program))


def check_budgets():
    q = Q(1, 255)
    upper = 8*q/(1-q)
    require(upper < Q(1, 16), "geometric budget")
    cases = 0
    for k, repeats in ((11, 1), (12, 2), (13, 4), (15, 16)):
        program = rename(rare_block(k)*repeats)
        laws = [counts_from(program, i) for i in (0, 1)]
        anchors = [tuple(max(range(4), key=row.__getitem__) for row in pair)
                   for pair in zip(*laws)]
        require(all(x != y for x, y in anchors), "distinct anchors")
        require(coefficient(program) >= Q(1023, 1024), "separation premise")
        mass = excursion_weight(program, anchors)
        require(0 < mass <= upper, "excursion sum")
        # After the first coin the waiting state and the tracking state tie.
        # Choosing the latter moves the excursion start one step forward,
        # doubling its unweighted probability on precisely that side.
        frames = [(0, 1, 2, 3), (3, 1, 0, 2), (2, 0, 3, 1), (1, 2, 3, 0)]
        skips = sum(anchors[t][i] == frames[t % 4][i+2]
                    for t in range(1, len(program), k) for i in (0, 1))
        require(mass == Q(2*repeats + skips, 1 << k), "renamed excursion weights")
        natural = [(0, 1)] * (k*repeats+1)
        require(excursion_weight(rare_block(k)*repeats, natural)
                == Q(2*repeats, 1 << k), "unrenamed excursion weights")
        cases += 1

    # Exercise the factor ordering in the backward cut construction.
    for k in range(2, 9):
        word = rare_block(k) * 4
        original = coefficient(word)
        pieces = []
        while word:
            for j in range(len(word)-1, -1, -1):
                if coefficient(word[j:]) <= Q(1023, 1024):
                    require(coefficient(word[j+1:]) > Q(1023, 1024),
                            "shortest contracting suffix")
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
    actual = [None] * (n+1)
    actual[n] = ID4
    for t in range(n-1, -1, -1):
        actual[t] = later(maps[t], actual[t+1])
    # Determine the first reachable distinguished state from every input,
    # using the actual tape with no rerouting.
    excursions = {}
    for j in range(n+1):
        for start in range(4):
            v = start
            for s in range(j+1, n+1):
                v = maps[s-1][v]
                if v in anchors[s]:
                    excursions[j, start] = (s, v)
                    break
    result = {}
    checked = multiple = extra = 0
    for j in range(n, -1, -1):
        for side in (0, 1):
            for start in range(4):
                if start == anchors[j][1-side]:
                    continue
                # Compute the rerouted trajectory and flags directly.
                v = start
                flags = []
                split = Counter()
                if v != anchors[j][side]:
                    jump = excursions.get((j, v))
                    if jump and jump[1] == anchors[jump[0]][1-side]:
                        split[jump[0]] += 1
                        extra += 1
                for t in range(j, n):
                    if v == anchors[t][side]:
                        jump = excursions.get((t, v))
                        if jump and jump[1] == anchors[jump[0]][1-side]:
                            split[jump[0]] += 1
                    v = maps[t][v]
                    if v == anchors[t+1][1-side]:
                        flags.append(t+1)
                        v = anchors[t+1][side]
                require(split == Counter(flags), "last-visit split")
                row = [int(y == v) for y in range(4)]
                for s in split:
                    pos = result[s, 1-side, anchors[s][1-side]]
                    neg = result[s, side, anchors[s][side]]
                    for k in range(4):
                        row[k] += pos[k] - neg[k]
                require(row == [int(y == actual[j][start]) for y in range(4)],
                        "signed excursion identity")
                result[j, side, start] = row
                checked += 1
                multiple += int(len(flags) > 1)
    return checked, multiple, extra


def check_telescope():
    counts = [0, 0, 0]
    programs = [rare_block(2) * 3, rare_block(3) * 2]
    for a in range(4):
        programs.append([
            (tuple((i*(a+j)+2*j+3) % 4 for i in range(4)),
             tuple(((3*i+1)*(j+1)+a*i*i) % 4 for i in range(4)))
            for j in range(6)])
    for program in programs:
        frames = [(0, 1), (3, 1), (2, 0), (1, 2)]
        program = rename(program)
        anchors = [frames[t % 4] for t in range(len(program)+1)]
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
            reps = [min(m, max(1, inv//8)) for m in sizes]
            counts = [0, 0, 0]
            for mask in range(1 << n):
                j = y = pairs = touch = 0
                for m, take in zip(sizes, reps):
                    amount = bin((mask >> j) & ((1 << take)-1)).count("1")
                    y += amount
                    pairs += comb(amount, 2)
                    touch += int(bool((mask >> j) & ((1 << m)-1)))
                    j += m
                require(touch >= y - pairs, "distinct touched units")
                weight = (inv-1)**(n-bin(mask).count("1"))
                for k, v in enumerate((y, pairs, touch)):
                    counts[k] += weight*v
                count += 1
            require(counts[0] == sum(reps)*inv**(n-1), "representative count")
            require(16*counts[1] <= counts[0], "collision loss")
            require(16*sum(reps) >= sum(min(inv, m) for m in sizes), "sampling rate")
    require((Q(15, 16)**64)*2 <= Q(1, 16), "pair subset tail")
    return count


def check_integer_bounds():
    # Compare exponents rather than constructing integers of doubly
    # exponential bit length. Include powers of two and nearby values.
    checks = 0
    for b in list(range(1, 257)) + [2**i+1 for i in range(9, 65)]:
        h = 2*b+50
        m = h+1
        c = 24*h+100
        cap = 256*(c+2*m+10)
        nu = 128*m*(cap+2)
        d = 1024*(nu+c+10)
        a = 2000*(d+nu+m+c+1)
        precision = 100*(a+1)
        g = (1 << 20)+10*a
        r = 16*(g+1)
        require(16384*r < (1 << min(1024, g//4-g//8)), "interior size drop")
        require(g//4*16 >= 3*g+20000, "mask moment exponent")
        require(r >= 4*(d+m+1), "word count")
        require(d > 91*nu+c+24+(2*m+1).bit_length(), "truncation exponent")
        require(a > 40*(d+m+1)+10*d+12*nu+c+20+(2*m+1).bit_length(),
                "comparison exponent")
        require(precision > 6*d + 2*d+c+100, "pattern error")
        require(c//2 > 8*h+h+6, "conditional error")
        require(h-b >= (5*(2*2048*(b+8)+1)).bit_length()+3, "cut budget")
        checks += 1
    return checks



def check_stopped_fourier():
    # Expand a matrix product to its second signed factor, and compare
    # with direct summation over all free completions. One-hot row
    # numerators are scaled by a power of two per step in both methods.
    program = rare_block(3) + [((1, 2, 3, 0), (2, 2, 1, 0)),
                               ((1, 3, 0, 1), (2, 1, 2, 0))]
    n = len(program)
    checks = 0
    for choice in product((-1, 0, 1), repeat=n):
        table = {(0, 0): 1}
        for mark, layer in zip(choice, program):
            nxt = Counter()
            for (degree, v), mass in table.items():
                if degree == 2 and mark >= 0:
                    nxt[degree, layer[mark][v]] += 2*mass
                    continue
                for bit, f in enumerate(layer):
                    nxt[degree, f[v]] += mass
                    if degree < 2 and mark >= 0:
                        nxt[degree+1, f[v]] += mass * (-1)**(bit+mark)
            table = nxt
        direct = Counter()
        for x in all_bits(n):
            v = 0
            for i, mark in enumerate(choice):
                v = program[i][x[i] if mark < 0 else mark][v]
            direct[v] += 1
        for v in range(4):
            require(direct[v] == sum(table[j, v] for j in range(3)),
                    "stopped Fourier row")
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
            i = (37*sample + 17*j + sample//(j+1)) % 101
            if i % 7 == 0:
                layer = (S3[i % 6], S3[(i+2) % 6])
            elif i % 7 == 1:
                layer = (RANK2[i % 18], RANK2[(i+1) % 18])
            elif i % 7 == 2:
                layer = ((0, 0, 0), ID3)
            else:
                layer = (RANK2[i % 18], S3[(i+2) % 6])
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
                for a in range(i+1, j):
                    possible = {later(f, g) for f in possible for g in layers[a] if g in S3}
                if any(len(set(later(f, g))) == 1 for f in possible
                       for g in layers[j] if len(set(g)) == 2):
                    danger.add((i, j))
        markers = {(i, j) for i, j in danger
                   if not any(i <= a <= b <= j and (a, b) != (i, j) for a, b in danger)}
        for cut in range(6):
            require(sum(i <= cut < j for i, j in markers) <= 3, "marker crossing")
        possible_gaps = set()
        hits = Counter()
        for x in all_bits(6):
            maps = [layer[b] for layer, b in zip(layers, x)]
            resets = [-1]+[i for i in slots if maps[i] not in S3]+[6]
            actual = {(i, j) for i, j in zip(resets, resets[1:])
                      if i == -1 or j == 6 or any(i <= a <= b <= j for a, b in markers)}
            by_cylinders = {(i, j) for i in [-1]+slots for j in slots+[6]
                            if i < j and (i == -1 or j == 6 or
                                         any(i <= a <= b <= j for a, b in markers))
                            and (i < 0 or maps[i] not in S3)
                            and (j == 6 or maps[j] not in S3)
                            and all(maps[l] in S3 for l in range(i+1, j))}
            require(actual == by_cylinders, "gap cylinder")
            possible_gaps.update(actual)
            for i, j in markers:
                out = ID3
                for f in maps[i:j+1]:
                    out = later(out, f)
                if len(set(out)) == 1:
                    hits[i, j] += 1
        def weight(i, j):
            return Q(1, 1 << sum(i < s < j for s in slots))
        for i, j in markers:
            require(Q(hits[i, j], 64) >= weight(i, j)/16, "marker probability")
            nontrivial += int(i < j)
        mass = sum(weight(i, j) for i, j in markers)
        require(sum(weight(i, j) for i, j in possible_gaps) <= 4 + 32*mass,
                "marker mass charge")
        words += 64
    require(nontrivial > 0, "missing two-ended markers")
    return words


def main():
    checks = (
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
    )
    for name, check in checks:
        print("PASS", name, check())
    print("All finite checks passed.")


if __name__ == "__main__":
    main()

