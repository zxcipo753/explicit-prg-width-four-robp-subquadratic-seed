"""Reference bit decoder for fixed-error ordered width-four branching programs.

Call seed_length(n, b) and output_bit(n, b, seed, i) with b >= 1.
The integer seed uses low bits first and the output index i starts at zero.
The bound is asymptotic. Feasible lengths use the finite-range fallback.
"""

from math import isqrt


def ceil_log(n):
    return (n - 1).bit_length()


def power_ceiling(n):
    return 1 << ceil_log(n)


def parameters(b):
    """The constants of the sampler, kept separate from any input program."""
    if b < 1:
        raise ValueError("b must be a positive integer")
    h = 2 * b + 50
    words = h + 1
    c = 24 * h + 100
    cap = 256 * (c + 2 * words + 10)
    nu = 128 * words * (cap + 2)
    d = 1024 * (nu + c + 10)
    a = 2000 * (d + nu + words + c + 1)
    precision = 100 * (a + 1)
    return h, words, c, cap, nu, d, a, precision


def multiply(x, y, t):
    """Multiply in a quadratic tower of binary dimension t, a power of two."""
    if not x or not y:
        return 0
    if x == 1 or y == 1:
        return x * y
    h = t // 2
    m = (1 << h) - 1
    x0, x1 = x & m, x >> h
    y0, y1 = y & m, y >> h
    low = multiply(x0, y0, h)
    high = multiply(x1, y1, h)
    z_coefficient = multiply(x0 ^ x1, y0 ^ y1, h) ^ low
    return (z_coefficient << h) | (low ^ multiply(high, 1 << (h - 1), h))


def field_power(x, i, t):
    value = 1
    while i:
        if i & 1:
            value = multiply(value, x, t)
        i >>= 1
        if i:
            x = multiply(x, x, t)
    return value


def field_bit(pair, i, t):
    """Evaluate the one-based monomial at the low field element."""
    x = pair & ((1 << t) - 1)
    y = pair >> t
    return bin(field_power(x, i, t) & y).count("1") & 1


def sb_length(m, q):
    """Seed cost for m bits, with parity bias at most 2**(-q)."""
    if not m:
        return 0
    return 2 * power_ceiling(q + ceil_log(2 * m))


def sb_slice(pair, t, start, count):
    """Consecutive output bits starting at a zero-based coordinate."""
    if not count:
        return 0
    x = pair & ((1 << t) - 1)
    y = pair >> t
    v = field_power(x, start + 1, t)
    word = 0
    for j in range(count):
        word |= (bin(v & y).count("1") & 1) << j
        if j + 1 < count:
            v = multiply(v, x, t)
    return word


def tree_sizes(height, q, t=0):
    """t=0 chooses the one-bit leaf. Positive t chooses the indexed leaf."""
    sizes = [2 * t if t else 1]
    for _ in range(height):
        sizes.append(sizes[-1] + sb_length(sizes[-1], q))
    return sizes


def tree_bit(seed, sizes, index, t=0):
    for level in range(len(sizes) - 2, -1, -1):
        width = sizes[level]
        left = seed & ((1 << width) - 1)
        if (index >> level) & 1:
            degree = (sizes[level + 1] - width) // 2
            left ^= sb_slice(seed >> width, degree, 0, width)
        seed = left
    return field_bit(seed, index + 1, t) if t else seed


def restriction_fields(n, L, precision):
    """Round count and the two seed lengths for the restriction and fill."""
    u = (precision + 50) * L
    rounds = isqrt(L - 1) + 1
    w = 3**8
    d0 = 32 * u
    q = (d0 + 3) * L
    # Compute the ceiling of the logarithm of 2 P_q exactly.
    two_p = (8 * w * (q + 2) ** (3 * w)) << (20 * (w + 1))
    c_x = 1 + ceil_log(w + 1) + ceil_log(d0 + 1) + d0 * ceil_log(two_p)
    q_round = 400 * u + 4 * c_x
    v0 = 256 * (precision + 50) * rounds + 2
    q_fill = 100 * u + 4 * ((1 << 20) * u) * (v0 + ceil_log(100 * u))
    return rounds, sb_length(n, q_round), sb_length(n, q_fill)


def mask_fields(n, L, g, precision):
    step = g // 8
    for left in range(L, 0, -step):
        l = max(0, left - step)
        yield l, sb_length(n * l, precision * L), sb_length(n, precision * L)


def layout(n, b):
    if n < 1:
        raise ValueError("n must be positive")
    h, _, _, _, _, _, a, precision = parameters(b)
    L = ceil_log(2 * n)
    g = L.bit_length() - 1
    if g < (1 << 20) + 10 * a:
        sizes = tree_sizes(L - 1, b + L + 5)
        return min(n, sizes[-1]), sizes, 0, None
    t = power_ceiling((precision + 2) * L)
    sizes = tree_sizes(L - 1, h + 20 + 2 * g, t)
    rounds, width, fill = restriction_fields(n, L, precision)
    bits = 2 * rounds * width + fill + sizes[-1]
    for _, mask_size, row_size in mask_fields(n, L, g, precision):
        bits += mask_size + row_size
    return bits, sizes, t, (L, g, precision, rounds, width, fill)


def seed_length(n, b):
    return layout(n, b)[0]


def output_bit(n, b, seed, i):
    """Return coordinate i without computing or storing the other outputs."""
    bits, sizes, t, fields = layout(n, b)
    if not 0 <= i < n:
        raise IndexError("output index outside [0,n)")
    if seed < 0 or seed.bit_length() > bits:
        raise ValueError("seed outside the specified binary cube")
    if fields is None:
        if bits == n:
            return (seed >> i) & 1
        return tree_bit(seed, sizes, i)

    def take(length):
        nonlocal seed
        value = seed & ((1 << length) - 1)
        seed >>= length
        return value

    L, g, precision, rounds, width, fill = fields
    value = None
    for _ in range(rounds):
        mask = take(width)
        assignment = take(width)
        if value is None and field_bit(mask, i + 1, width // 2) == 0:
            value = field_bit(assignment, i + 1, width // 2)
    final = take(fill)
    if value is None:
        value = field_bit(final, i + 1, fill // 2)
    for l, mask_size, row_size in mask_fields(n, L, g, precision):
        mask = take(mask_size)
        row = take(row_size)
        if not sb_slice(mask, mask_size // 2, i * l, l):
            value ^= field_bit(row, i + 1, row_size // 2)
    return value ^ tree_bit(seed, sizes, i, t)

