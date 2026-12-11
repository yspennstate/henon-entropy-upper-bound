#!/usr/bin/env python3
"""Integer-arithmetic cycle certificate for the classical Hénon map."""
import argparse
from bisect import bisect_left
from collections import deque

D = 1 << 48
E = 1000
VERTICES = ((-27930, 29400), (27720, 9310), (26145, -9800), (-22260, -35000))
SIDES = tuple(
    (by - ay, ax - bx, (by - ay) * ax + (ax - bx) * ay)
    for (ax, ay), (bx, by) in zip(VERTICES, VERTICES[1:] + VERTICES[:1])
)


def intersects_polygon(i, j, scale):
    # Clockwise edges: (by-ay)x + (ax-bx)y >= c/15000.
    return all(
        15000 * (a * (i + (a > 0)) + b * (j + (b > 0))) >= c * scale
        for a, b, c in SIDES
    )


def forward_columns(i, j, scale):
    den = 10 * scale
    sq_hi = max(i * i, (i + 1) ** 2)
    sq_lo = 0 if i <= 0 <= i + 1 else min(i * i, (i + 1) ** 2)
    return (
        ((14 * scale + 3 * j) * scale - 10 * sq_hi) // den,
        ((14 * scale + 3 * (j + 1)) * scale - 10 * sq_lo) // den,
    )


def prune(keys, scale):
    ids = {key: n for n, key in enumerate(keys)}
    edges = []
    reverse = [[] for _ in keys]
    for u, (i, j) in enumerate(keys):
        lo, hi = forward_columns(i, j, scale)
        adjacent = [ids[k, i] for k in range(lo, hi + 1) if (k, i) in ids]
        for v in adjacent:
            reverse[v].append(u)
        edges.append(adjacent)
    indeg = list(map(len, reverse))
    outdeg = list(map(len, edges))
    dead = [False] * len(keys)
    queue = deque(u for u in range(len(keys)) if not (indeg[u] and outdeg[u]))
    for u in queue:
        dead[u] = True
    while queue:
        u = queue.popleft()
        for v in edges[u]:
            indeg[v] -= 1
            if not dead[v] and indeg[v] == 0:
                dead[v] = True
                queue.append(v)
        for v in reverse[u]:
            outdeg[v] -= 1
            if not dead[v] and outdeg[v] == 0:
                dead[v] = True
                queue.append(v)
    kept = [u for u in range(len(keys)) if not dead[u]]
    new_id = {u: i for i, u in enumerate(kept)}
    return [keys[u] for u in kept], [
        [new_id[v] for v in edges[u] if not dead[v]] for u in kept
    ]


def box_graph(resolution):
    keys = [(i, j) for i in range(-16, 16) for j in range(-16, 16)
            if intersects_polygon(i, j, 8)]
    edges = []
    for power in range(3, resolution + 1):
        scale = 1 << power
        if power > 3:
            keys = [(2 * i + di, 2 * j + dj) for i, j in keys
                    for di in (0, 1) for dj in (0, 1)
                    if intersects_polygon(2 * i + di, 2 * j + dj, scale)]
        keys, edges = prune(keys, scale)
        print(f"scale={scale:5d} boxes={len(keys):7d} edges={sum(map(len, edges)):8d}", flush=True)
    return keys, edges


class I:
    """Closed interval whose endpoints are integer multiples of 1/D."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        return I(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return I(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        a = self.lo * other.lo
        b = self.lo * other.hi
        c = self.hi * other.lo
        d = self.hi * other.hi
        return I(min(a, b, c, d) // D, -(-max(a, b, c, d) // D))

    def sq(self):
        a, b = self.lo ** 2, self.hi ** 2
        lo = 0 if self.lo <= 0 <= self.hi else min(a, b)
        return I(lo // D, -(-max(a, b) // D))

    def __truediv__(self, other):
        if other.lo <= 0:
            raise ArithmeticError("denominator enclosure is not positive")
        return self * I(D * D // other.hi, -(-D * D // other.lo))


def rat(a, b=1):
    return I(a * D // b, -(-a * D // b))


A, B, ONE, TWO, FOUR, NEG_TWO = rat(7, 5), rat(3, 10), rat(1), rat(2), rat(4), rat(-2)
COEFF = tuple(tuple(rat(n, 10**8) for n in row) for row in (
    (45416294, 58251124, 2051351),
    (-471319, -797723, 29228175),
    (6763341, 1598408, -3030162),
))


def metric(x, y):
    a, b, c = (p + q * x + r * y for p, q, r in COEFF)
    bb = b.sq()
    return ONE + a.sq() + bb, b * (a + c), ONE + bb + c.sq()


def trace_upper(x, y):
    u = A + B * y - x.sq()
    v = A + B * x - u.sq()
    p, q, r = metric(x, y)
    pp, qq, rr = metric(v, u)
    a, b, c, d = B + FOUR * x * u, NEG_TWO * B * u, NEG_TWO * x, B
    # Entries of the symmetric matrix M^T P(F^2(z)) M.
    s = pp * a.sq() + TWO * qq * a * c + rr * c.sq()
    t = pp * a * b + qq * (a * d + b * c) + rr * c * d
    w = pp * b.sq() + TWO * qq * b * d + rr * d.sq()
    determinant = p * r - q.sq()
    determinant.lo = max(determinant.lo, D)  # P=I+S^2 gives det P >= 1.
    return ((r * s - TWO * q * t + p * w) / determinant).hi


def thresholds(low=-12000, high=12000):
    upper = [D]
    for _ in range(high):
        upper.append(upper[-1] * (E + 1) // E)
    lower = [D]
    for _ in range(-low):
        lower.append(lower[-1] * E // (E + 1))
    return lower[:0:-1] + upper, low


def weights(keys, resolution, sub_power):
    values, low = thresholds()
    subdivisions = 1 << sub_power
    step = D >> (resolution + sub_power)
    result = []
    for i, j in keys:
        x0, y0 = i * (D >> resolution), j * (D >> resolution)
        bound = max(trace_upper(I(x, x + step), I(y, y + step))
                    for x in range(x0, x0 + step * subdivisions, step)
                    for y in range(y0, y0 + step * subdivisions, step))
        index = bisect_left(values, bound)
        if index == len(values):
            raise ArithmeticError("norm exceeds threshold table")
        result.append(index + low)
    return result


def potential(edges, costs, passes):
    """Find p[u] >= costs[u] + p[v] for each edge u -> v."""
    n = len(edges)
    p = [0] * n
    for k in range(1, passes + 1):
        candidate = [max(0, costs[u] + max((p[v] for v in row), default=0))
                     for u, row in enumerate(edges)]
        if candidate == p:
            return p, k
        p = candidate
    return None, passes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resolution", type=int, default=10)
    parser.add_argument("--sub-power", type=int, default=0)
    parser.add_argument("--target", type=int, default=2660)
    parser.add_argument("--passes", type=int, default=200)
    args = parser.parse_args()
    if not (3 <= args.resolution <= 14 and 0 <= args.sub_power <= 4):
        parser.error("resolution or subdivision outside the supported range")
    print(f"resolution={args.resolution} sub_power={args.sub_power} target={args.target} seed=none", flush=True)
    keys, one = box_graph(args.resolution)
    two = [sorted({v for w in row for v in one[w]}) for row in one]
    print(f"two-step edges={sum(map(len, two))}", flush=True)
    wt = weights(keys, args.resolution, args.sub_power)
    print(f"weight range={min(wt, default=0)}..{max(wt, default=0)}", flush=True)
    p, passes = potential(two, [w - args.target for w in wt], args.passes)
    if p is None:
        print(f"potential did not stabilize in {passes} passes", flush=True)
        return 1
    for u, row in enumerate(two):
        for v in row:
            if p[u] + args.target < wt[u] + p[v]:
                raise ArithmeticError("edge inequality failed")
    print(f"verified edge inequalities: passes={passes} potential_max={max(p, default=0)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
