"""Bit decoder for ordered width-four branching programs, with error 2**(-b).

All seeds are ordinary uniform bits. The paper gives the uniform seed bound.
For practical lengths the conservative cutoff chooses an ordinary XOR tree
or direct bits. The large-length sampler is implemented separately below.
The field sampler and the two trees are specified in Section 2.
"""

from math import isqrt
from typing import NamedTuple


def ceil_log(n):
    return (n - 1).bit_length()


def power_ceiling(n):
    return 1 << ceil_log(n)


class Bounds(NamedTuple):
    beta: int
    depth: int
    words: int
    c: int
    budget: int
    retained: int
    nu: int
    truncation: int
    a: int
    moment: int
    row: int
    base: int


def depth_for(b):
    """Least h with 8**(h-1) * (h-1)! >= 2**(2*b+60)."""
    if b < 1:
        raise ValueError("b must be a positive integer")
    h, mass = 1, 1
    while mass.bit_length() <= 2 * b + 60:
        mass *= 8 * h
        h += 1
    return h


def parameters(b, g):
    if g < 1:
        raise ValueError("g must be positive")
    beta = 2 * b + 50
    h = depth_for(b)
    m = h + 1
    c = 64 * beta
    budget = 4 * (c + m + 10)
    retained = 8 * (budget + c + 2 * m + 10)
    nu = (1 << 20) * (budget + 2 * m + 1)
    d = 1024 * (nu + retained + 1)
    a = 2048 * (d + nu + retained + 1)
    k = 128 * ((a + g + 20 + g - 1) // g)
    row = 4096 * (h + k)
    base = 100 * (a + row + 1)
    return Bounds(beta, h, m, c, budget, retained, nu, d, a, k, row, base)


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


def sampler_layout(n, b):
    """Internal large-length layout. The choice of branch is made by layout."""
    L = ceil_log(2 * n)
    g = L.bit_length() - 1
    if g < 8:
        raise ValueError("the sparse schedule requires g >= 8")
    p = parameters(b, g)
    t = power_ceiling((p.base + 2) * L)
    sizes = tree_sizes(L - 1, p.beta + 20 + 2 * g, t)
    rounds, width, fill = restriction_fields(n, L, p.base)
    bits = 2 * rounds * width + fill + sizes[-1]
    for _, mask_size, row_size in mask_fields(n, L, g, p.row):
        bits += mask_size + row_size
    return bits, sizes, t, (L, g, p.row, rounds, width, fill)


def layout(n, b):
    if not isinstance(n, int) or not isinstance(b, int) or n < 1 or b < 1:
        raise ValueError("n and b must be positive integers")
    if b >= n:
        return n, None, 0, None
    L = ceil_log(2 * n)
    g = L.bit_length() - 1
    # The preliminary bound avoids computing a huge factorial on fallback.
    if g >= (1 << 20) and b <= g * g and depth_for(b) <= g:
        return sampler_layout(n, b)
    sizes = tree_sizes(L - 1, b + L + 5)
    return min(n, sizes[-1]), sizes, 0, None


def seed_length(n, b):
    return layout(n, b)[0]


def output_bit(n, b, seed, i):
    return _decode(n, seed, i, layout(n, b))


def _decode(n, seed, i, plan):
    bits, sizes, t, fields = plan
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
