#!/usr/bin/env python3
"""Check the Hénon bound using matrix inequalities and fixed-length paths."""
import argparse
from collections import deque
from fractions import Fraction

UNIT = 2**40
BASE_DEN = 512
LIMIT = 1365
POLYGON = (
    (Fraction(-931, 500), Fraction(49, 25)),
    (Fraction(231, 125), Fraction(931, 1500)),
    (Fraction(1743, 1000), Fraction(-49, 75)),
    (Fraction(-371, 250), Fraction(-7, 3)),
)


def floor_divisors(a, b):
    return a // b, -(-a // b)


class Interval:
    """An enclosing pair of integers in units of 2^-40."""
    __slots__ = ("left", "right")

    def __init__(self, left, right):
        self.left, self.right = left, right

    @classmethod
    def constant(cls, numerator, denominator=1):
        return cls(*floor_divisors(UNIT * numerator, denominator))

    def __add__(self, other):
        return Interval(self.left + other.left, self.right + other.right)

    def __neg__(self):
        return Interval(-self.right, -self.left)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        endpoints = (
            self.left * other.left, self.left * other.right,
            self.right * other.left, self.right * other.right,
        )
        return Interval(min(endpoints) // UNIT, -(-max(endpoints) // UNIT))

    def square(self):
        upper = max(abs(self.left), abs(self.right))
        lower = max(self.left, -self.right, 0)
        return Interval(lower**2 // UNIT, -(-upper**2 // UNIT))


a = Interval.constant(14, 10)
b = Interval.constant(3, 10)
one = Interval.constant(1)
minus_two = Interval.constant(-2)
coefs = tuple(tuple(Interval.constant(c, 10**8) for c in row) for row in (
    (45416294, 58251124, 2051351),
    (-471319, -797723, 29228175),
    (6763341, 1598408, -3030162),
))


def vertices_cross(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def halfplanes():
    planes = []
    for p, q in zip(POLYGON, POLYGON[1:] + POLYGON[:1]):
        dx = int((q[0] - p[0]) * 15000)
        dy = int((q[1] - p[1]) * 15000)
        rhs = dx * int(p[1] * 15000) - dy * int(p[0] * 15000)
        planes.append((-dy, dx, rhs))
    return planes


PLANES = halfplanes()


def meets_halfplanes(i, j, scale):
    return all(
        15000 * (ax * (i + (ax < 0)) + ay * (j + (ay < 0))) <= c * scale
        for ax, ay, c in PLANES
    )


def square_range(left, right):
    return (0 if left <= 0 <= right else min(left**2, right**2),
            max(left**2, right**2))


def one_step_range(i, j, scale):
    """Enclose scale times the first coordinate in units of 1/(10*scale)."""
    sq_min, sq_max = square_range(i, i + 1)
    return (
        14 * scale**2 + 3 * j * scale - 10 * sq_max,
        14 * scale**2 + 3 * (j + 1) * scale - 10 * sq_min,
    )


def predecessor_graph(cells, scale):
    # A source (j,l) can reach target (i,j) only if its first-coordinate
    # range meets the closed target column. Enumerate possible l from this
    # inequality rather than enumerating the images of source boxes.
    ids = {cell: ind for ind, cell in enumerate(cells)}
    forward = [[] for _ in cells]
    backward = [[] for _ in cells]
    for v, (i, j) in enumerate(cells):
        sq_min, sq_max = square_range(j, j + 1)
        low = 10 * scale * i - 14 * scale**2 + 10 * sq_min
        high = 10 * scale * (i + 1) - 14 * scale**2 + 10 * sq_max
        low = -(-low // (3 * scale)) - 1
        high //= 3 * scale
        for ell in range(low, high + 1):
            u = ids.get((j, ell))
            if u is not None:
                forward[u].append(v)
                backward[v].append(u)
    return forward, backward


def core(cells, forward, backward):
    next_count = list(map(len, forward))
    prev_count = list(map(len, backward))
    active = [True] * len(cells)
    queue = deque(i for i in range(len(cells)) if min(next_count[i], prev_count[i]) == 0)
    while queue:
        i = queue.popleft()
        if not active[i]:
            continue
        active[i] = False
        for j in backward[i]:
            next_count[j] -= 1
            if active[j] and next_count[j] == 0:
                queue.append(j)
        for j in forward[i]:
            prev_count[j] -= 1
            if active[j] and prev_count[j] == 0:
                queue.append(j)
    return [cell for cell, keep in zip(cells, active) if keep]


def dyadic_cover(power):
    cells = [(i, j) for i in range(-2, 2) for j in range(-2, 2)]
    for k in range(power + 1):
        scale = 2**k
        cells = [cell for cell in cells if meets_halfplanes(*cell, scale)]
        forward, backward = predecessor_graph(cells, scale)
        cells = core(cells, forward, backward)
        print(f"scale={scale:5d} boxes={len(cells):7d}", flush=True)
        if k < power:
            cells = [(2 * i + a, 2 * j + b) for i, j in cells for a in (0, 1) for b in (0, 1)]
    return cells


def two_step_graph(cells, scale):
    """Compute F² transition enclosures using the target row to restrict u."""
    ids = {cell: ind for ind, cell in enumerate(cells)}
    graph = []
    den = 10 * scale
    for i, j in cells:
        low, high = one_step_range(i, j, scale)
        targets = []
        for row in range(low // den, high // den + 1):
            ul = max(low, den * row)
            uh = min(high, den * (row + 1))
            sq_min, sq_max = square_range(ul, uh)
            # Express scale*v with the common denominator scale*den**2.
            constant = (14 * scale + 3 * i) * (scale * den**2 // 10)
            vl = (constant - sq_max) // (scale * den**2)
            vh = (constant + 3 * (scale * den**2 // 10) - sq_min) // (scale * den**2)
            for col in range(vl, vh + 1):
                index = ids.get((col, row))
                if index is not None:
                    targets.append(index)
        graph.append(targets)
    return graph


def auxiliary(x, y):
    return tuple(c + dx * x + dy * y for c, dx, dy in coefs)


def gram(first, second):
    left = first[0].square()
    off = first[0] * second[0]
    right = second[0].square()
    for a, b in zip(first[1:], second[1:]):
        left = left + a.square()
        off = off + a * b
        right = right + b.square()
    return left, off, right


def loewner_envelope(p, q, r, upper):
    # In units of 1/(2*UNIT), move off-diagonal uncertainty to the diagonal.
    width = q.right - q.left
    if upper:
        return 2 * p.right + width, q.left + q.right, 2 * r.right + width
    return 2 * p.left - width, q.left + q.right, 2 * r.left - width


def matrices(x, y):
    u = a + b * y - x.square()
    v = a + b * x - u.square()
    s, t, d = auxiliary(x, y)
    p = loewner_envelope(one + s.square() + t.square(),
                        s * t + t * d, one + t.square() + d.square(), upper=False)
    m = minus_two * x
    n = minus_two * u
    # The columns of DF(F(z)) DF(z).
    e, f = n * m + b, m
    g, h = n * b, b
    s, t, d = auxiliary(v, u)
    left = e, f, s * e + t * f, t * e + d * f
    right = g, h, s * g + t * h, t * g + d * h
    return p, loewner_envelope(*gram(left, right), upper=True)


def endpoints():
    positive = [UNIT]
    negative = [UNIT]
    for _ in range(6000):
        positive.append(positive[-1] * (BASE_DEN + 1) // BASE_DEN)
        negative.append(negative[-1] * BASE_DEN // (BASE_DEN + 1))
    return negative[:0:-1] + positive


def least_weight(lower, upper, powers):
    p, q, r = lower
    if p <= 0 or p * r <= q * q:
        raise ArithmeticError("positive lower matrix required for binary search")
    a, b, c = (UNIT * x for x in upper)

    def sufficient(t):
        left, off, right = t * p - a, t * q - b, t * r - c
        return left > 0 and left * right >= off * off

    if not sufficient(powers[-1]):
        raise ArithmeticError("derivative exceeds the largest threshold")
    lo, hi = 0, len(powers) - 1
    while lo < hi:
        search = (lo + hi) // 2
        if sufficient(powers[search]):
            hi = search
        else:
            lo = search + 1
    if not sufficient(powers[lo]):
        raise ArithmeticError("matrix inequality failed")
    return lo - 6000


def weighted_paths(graph, weights, bound, max_steps):
    totals = [0] * len(graph)
    for k in range(1, max_steps + 1):
        next_totals = []
        for i, targets in enumerate(graph):
            continuation = max((totals[j] for j in targets if totals[j] is not None), default=None)
            next_totals.append(None if continuation is None else weights[i] - bound + continuation)
        totals = next_totals
        maximal = max((t for t in totals if t is not None), default=0)
        if maximal <= 0:
            return k, maximal
    raise ArithmeticError(f"no finite path bound at {max_steps} steps, excess {maximal}")


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def fixed_point_checks():
    def polynomial(s):
        return s * s + Fraction(7, 10) * s - Fraction(7, 5)

    neg_left, neg_right = Fraction(-1584, 1000), Fraction(-1583, 1000)
    pos_left, pos_right = Fraction(883, 1000), Fraction(884, 1000)
    require(polynomial(neg_left) > 0 > polynomial(neg_right), "negative fixed point bracket")
    require(polynomial(pos_left) < 0 < polynomial(pos_right), "positive fixed point bracket")
    ax, ay, c = PLANES[-1]
    require(all(15000 * (ax + ay) * s > c for s in (neg_left, neg_right)),
            "negative fixed point outside Q")
    require(all(15000 * (ax + ay) * s < c for ax, ay, c in PLANES
                for s in (pos_left, pos_right)), "positive fixed point inside Q")
    print("fixed point brackets and polygon tests passed", flush=True)


def boundary_checks():
    require(all(vertices_cross(POLYGON[i], POLYGON[(i + 1) % 4], POLYGON[(i + 2) % 4]) < 0
                for i in range(4)), "cyclic polygon orientation")
    require(all(15000 * coordinate == int(15000 * coordinate)
                for p in POLYGON for coordinate in p), "polygon denominator")
    require(all(-2 < x < 2 for x, _ in POLYGON), "strict horizontal containment")
    require(square_range(-1, 0) == (0, 1), "square with zero endpoint")
    require(square_range(-2, 1) == (0, 4), "square crossing zero")
    require(square_range(-3, -2) == (4, 9), "negative square interval")
    require(square_range(2, 3) == (4, 9), "positive square interval")
    # F(1,2)=(1,1) is exactly on both grid boundaries.
    cells = [(10, 19), (10, 20), (10, 10), (7, 10)]
    graph, _ = predecessor_graph(cells, 10)
    require(2 in graph[1], "boundary edge at an integer image coordinate")
    # The next iterate is F(1,1)=(7/10,1).
    direct = two_step_graph(cells, 10)
    require(3 in direct[1], "two-step boundary edge")
    require(weighted_paths([[1], [0]], [5, 1], 3, 3) == (2, 0), "two-cycle exact threshold")
    require(weighted_paths([[]], [100], 0, 1) == (1, 0), "walk of positive length at a sink")
    print("boundary checks passed", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resolution", type=int, default=9)
    parser.add_argument("--steps", type=int, default=200)
    parser.add_argument("--bound", type=int, default=LIMIT)
    args = parser.parse_args()
    if not 0 <= args.resolution <= 12:
        parser.error("resolution must lie between 0 and 12")
    print(f"resolution={args.resolution} bound={args.bound} seed=none", flush=True)
    boundary_checks()
    fixed_point_checks()
    cells = dyadic_cover(args.resolution)
    scale = 2**args.resolution
    graph = two_step_graph(cells, scale)
    print(f"two-step edges={sum(map(len, graph))}", flush=True)
    step = UNIT // scale
    powers = endpoints()
    weights = [
        least_weight(*matrices(Interval(i * step, (i + 1) * step),
                               Interval(j * step, (j + 1) * step)), powers)
        for i, j in cells
    ]
    print(f"weight range={min(weights, default=0)}..{max(weights, default=0)}", flush=True)
    length, excess = weighted_paths(graph, weights, args.bound, args.steps)
    print(f"verified finite path bound: length={length} max_excess={excess}", flush=True)


if __name__ == "__main__":
    main()
