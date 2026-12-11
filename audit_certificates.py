"""Exact replay of the graph and interval constructions of the two entropy certificates."""

import argparse
from bisect import bisect_left
from collections import deque

VERTEX_UNIT = 15000
VERTICES = ((-27930, 29400), (27720, 9310), (26145, -9800), (-22260, -35000))
SIDES = tuple(
    (px, py, py - qy, qx - px)
    for (px, py), (qx, qy) in zip(VERTICES, VERTICES[1:] + VERTICES[:1])
)
COEFFICIENTS = (
    (45416294, 58251124, 2051351),
    (-471319, -797723, 29228175),
    (6763341, 1598408, -3030162),
)


def polygon_box(i, j, d):
    for px, py, cx, cy in SIDES:
        x = VERTEX_UNIT * (i + (cx < 0)) - d * px
        y = VERTEX_UNIT * (j + (cy < 0)) - d * py
        if cx * x + cy * y > 0:
            return False
    return True


def square_range(lo, hi):
    return (0 if lo <= 0 <= hi else min(lo * lo, hi * hi), max(lo * lo, hi * hi))


def first_range(i, j, d):
    """Enclose u exactly with denominator 10*d*d."""
    low_square, high_square = square_range(i, i + 1)
    return (
        14 * d * d + 3 * j * d - 10 * high_square,
        14 * d * d + 3 * (j + 1) * d - 10 * low_square,
    )


def one_step(boxes, d, closed):
    indices = {box: index for index, box in enumerate(boxes)}
    successors = []
    predecessors = [[] for _ in boxes]
    for source, (i, j) in enumerate(boxes):
        lo, hi = first_range(i, j, d)
        children = []
        for k in range((lo - closed) // (10 * d), hi // (10 * d) + 1):
            target = indices.get((k, i))
            if target is not None:
                children.append(target)
                predecessors[target].append(source)
        successors.append(children)
    indegrees = list(map(len, predecessors))
    outdegrees = list(map(len, successors))
    live = [True] * len(boxes)
    pending = deque(
        index for index, (ins, outs) in enumerate(zip(indegrees, outdegrees))
        if not ins or not outs
    )
    while pending:
        index = pending.popleft()
        if not live[index]:
            continue
        live[index] = False
        for target in successors[index]:
            if live[target]:
                indegrees[target] -= 1
                if indegrees[target] == 0:
                    pending.append(target)
        for source in predecessors[index]:
            if live[source]:
                outdegrees[source] -= 1
                if outdegrees[source] == 0:
                    pending.append(source)
    keep = [index for index, alive in enumerate(live) if alive]
    renumber = {index: number for number, index in enumerate(keep)}
    return (
        [boxes[index] for index in keep],
        [[renumber[target] for target in successors[index] if live[target]] for index in keep],
    )


def build_graph(d, last_scale, closed):
    boxes = [(i, j) for i in range(-2 * d, 2 * d) for j in range(-2 * d, 2 * d)]
    while True:
        boxes, successors = one_step(
            [box for box in boxes if polygon_box(*box, d)], d, closed
        )
        print(f"scale={d} retained={len(boxes)} one_step_edges={sum(map(len, successors))}")
        assert boxes and all(successors)
        if d == last_scale:
            return boxes, successors
        boxes = [
            (2 * i + di, 2 * j + dj)
            for i, j in boxes
            for di in (0, 1)
            for dj in (0, 1)
        ]
        d *= 2


def direct_graph(boxes, d):
    indices = {box: index for index, box in enumerate(boxes)}
    denominator = 10 * d * d
    fixed, fixed_remainder = divmod(7 * denominator**2, 5)
    linear, linear_remainder = divmod(3 * denominator**2, 10 * d)
    assert fixed_remainder == linear_remainder == 0
    successors = []
    for i, j in boxes:
        lo, hi = first_range(i, j, d)
        edges = []
        for row in range(lo // (10 * d), hi // (10 * d) + 1):
            row_lo = max(lo, row * 10 * d)
            row_hi = min(hi, (row + 1) * 10 * d)
            assert row_lo <= row_hi
            low_square, high_square = square_range(row_lo, row_hi)
            low_v = fixed + linear * i - high_square
            high_v = fixed + linear * (i + 1) - low_square
            for column in range(d * low_v // denominator**2, d * high_v // denominator**2 + 1):
                target = indices.get((column, row))
                if target is not None:
                    edges.append(target)
        successors.append(edges)
    return successors


class FixedIntervals:
    """Endpoints are integer multiples of 1/D; division // rounds toward -infinity."""

    def __init__(self, bits):
        self.D = 1 << bits
        self.one = (self.D, self.D)
        self.a = self.rational(7, 5)
        self.b = self.rational(3, 10)
        self.coefficients = [
            tuple(self.rational(value, 10**8) for value in row)
            for row in COEFFICIENTS
        ]

    def rational(self, numerator, denominator):
        scaled = self.D * numerator
        return scaled // denominator, -(-scaled // denominator)

    @staticmethod
    def add(*terms):
        return sum(term[0] for term in terms), sum(term[1] for term in terms)

    @staticmethod
    def subtract(left, right):
        return left[0] - right[1], left[1] - right[0]

    @staticmethod
    def times(k, value):
        return (k * value[0], k * value[1]) if k >= 0 else (k * value[1], k * value[0])

    def multiply(self, left, right):
        endpoints = tuple(a * b for a in left for b in right)
        return min(endpoints) // self.D, -(-max(endpoints) // self.D)

    def square(self, value):
        lo, hi = square_range(*value)
        return lo // self.D, -(-hi // self.D)

    def reciprocal(self, value):
        lo, hi = value
        assert 0 < lo <= hi
        return self.D**2 // hi, -(-self.D**2 // lo)

    def s_entries(self, x, y):
        return tuple(
            self.add(constant, self.multiply(x_coeff, x), self.multiply(y_coeff, y))
            for constant, x_coeff, y_coeff in self.coefficients
        )

    def p_entries(self, x, y):
        a, b, c = self.s_entries(x, y)
        b2 = self.square(b)
        return (
            self.add(self.one, self.square(a), b2),
            self.multiply(b, self.add(a, c)),
            self.add(self.one, b2, self.square(c)),
        )

    def box_data(self, i, j, d):
        unit = self.D // d
        assert self.D == unit * d
        x = (i * unit, (i + 1) * unit)
        y = (j * unit, (j + 1) * unit)
        u = self.subtract(self.add(self.a, self.multiply(self.b, y)), self.square(x))
        v = self.subtract(self.add(self.a, self.multiply(self.b, x)), self.square(u))
        m = (
            self.add(self.b, self.times(4, self.multiply(x, u))),
            self.times(-2, self.multiply(self.b, u)),
            self.times(-2, x),
            self.b,
        )
        return self.p_entries(x, y), m, (v, u)

    def matrix_product(self, entries, matrix):
        a, b, c = entries
        g, h, i, j = matrix

        def dot(left1, right1, left2, right2):
            return self.add(self.multiply(left1, right1), self.multiply(left2, right2))

        return dot(a, g, b, i), dot(a, h, b, j), dot(b, g, c, i), dot(b, h, c, j)

    def trace_upper(self, p_entries, m, image):
        p, q, r = p_entries
        g, h, i, j = m
        pg, ph, pi, pj = self.matrix_product(self.p_entries(*image), m)
        s = self.add(self.multiply(g, pg), self.multiply(i, pi))
        t = self.add(self.multiply(g, ph), self.multiply(i, pj))
        e = self.add(self.multiply(h, ph), self.multiply(j, pj))
        denominator = self.subtract(self.multiply(p, r), self.square(q))
        numerator = self.add(
            self.multiply(r, s), self.times(-2, self.multiply(q, t)), self.multiply(p, e)
        )
        assert denominator[1] >= self.D
        return self.multiply(
            numerator, self.reciprocal((max(self.D, denominator[0]), denominator[1]))
        )[1]

    @staticmethod
    def loewner(entries, upper):
        """Return integer matrix entries in units of 1/(2D), including half units."""
        a, b, c = entries
        mid = b[0] + b[1]
        radius = b[1] - b[0]
        if upper:
            return 2 * a[1] + radius, mid, 2 * c[1] + radius
        return 2 * a[0] - radius, mid, 2 * c[0] - radius

    def matrix_bounds(self, p_entries, m, image):
        g, h, i, j = m
        sg, sh, si, sj = self.matrix_product(self.s_entries(*image), m)
        rows = ((g, h), (i, j), (sg, sh), (si, sj))
        h_entries = (
            self.add(*(self.square(left) for left, _ in rows)),
            self.add(*(self.multiply(left, right) for left, right in rows)),
            self.add(*(self.square(right) for _, right in rows)),
        )
        lower, upper = self.loewner(p_entries, False), self.loewner(h_entries, True)
        a, b, c = lower
        assert a > 0 and a * c > b * b
        return lower, upper


def power_table(D, num, den, limit):
    positive, negative = [D], [D]
    for _ in range(limit):
        positive.append(num * positive[-1] // den)
        negative.append(den * negative[-1] // num)
    powers = tuple(reversed(negative[1:])) + tuple(positive)
    assert all(a <= b for a, b in zip(powers, powers[1:]))
    return powers


def trace_weights(boxes, d):
    intervals = FixedIntervals(48)
    limit = 12000
    powers = power_table(intervals.D, 1001, 1000, limit)
    weights = []
    for i, j in boxes:
        upper = intervals.trace_upper(*intervals.box_data(i, j, d))
        index = bisect_left(powers, upper)
        assert index < len(powers) and 0 < upper <= powers[index]
        assert index == 0 or powers[index - 1] < upper
        weights.append(index - limit)
    return weights


def matrix_weights(boxes, d):
    intervals = FixedIntervals(40)
    limit = 6000
    powers = power_table(intervals.D, 513, 512, limit)
    weights = []
    for i, j in boxes:
        lower, upper = intervals.matrix_bounds(*intervals.box_data(i, j, d))
        a, b, c = lower
        e, t, s = (intervals.D * value for value in upper)

        def accepted(index):
            power = powers[index]
            lead = power * a - e
            off = power * b - t
            last = power * c - s
            return lead > 0 and lead * last >= off * off

        left, right = 0, len(powers) - 1
        assert accepted(right)
        while left < right:
            middle = (left + right) // 2
            if accepted(middle):
                right = middle
            else:
                left = middle + 1
        assert accepted(left) and (left == 0 or not accepted(left - 1))
        weights.append(left - limit)
    return weights


def potential_certificate(graph, weights):
    threshold = 2640
    potential = [0] * len(graph)
    for number in range(1, 1001):
        updated = [
            max(0, weight - threshold + max(potential[target] for target in targets))
            for targets, weight in zip(graph, weights)
        ]
        if updated == potential:
            maximum = max(potential)
            max_edge = max(
                weight + potential[target] - potential[index]
                for index, (targets, weight) in enumerate(zip(graph, weights))
                for target in targets
            )
            assert max_edge <= threshold
            print(f"fixed_pass={number} max_potential={maximum} max_edge={max_edge}")
            print(f"unadjusted_weight_excess={max(weights) - threshold}")
            return
        potential = updated
    raise AssertionError("potential did not stabilize in 1000 passes")


def path_certificate(graph, weights):
    threshold, length = 1351, 141
    costs = [weight - threshold for weight in weights]
    # A cost is never summed with this sentinel. Inductively it denotes no walk.
    no_walk = -(1 << 30)
    assert no_walk < length * min(0, min(costs))
    scores = [0] * len(graph)
    for _ in range(length):
        updated = []
        for cost, targets in zip(costs, graph):
            best = max(map(scores.__getitem__, targets), default=no_walk)
            updated.append(best + cost if best != no_walk else no_walk)
        scores = updated
    maximum = max(scores)
    print(f"path_length={length} max_cost={maximum}")
    assert no_walk < maximum < 0
    print(f"max_cost_at_threshold_{threshold - 1}={maximum + length}")


def fixed_point_index(d):
    # The positive root of 10*x*x+7*x-14=0 lies between these endpoints.
    lower, upper, denom = 8838, 8840, 10000
    def numerator(p):
        return 10 * p * p + 7 * p * denom - 14 * denom * denom

    assert numerator(lower) < 0 < numerator(upper)
    for px, py, cx, cy in SIDES:
        assert all(
            (cx + cy) * endpoint * VERTEX_UNIT < (cx * px + cy * py) * denom
            for endpoint in (lower, upper)
        )
    i = lower * d // denom
    assert i == upper * d // denom
    return i, i


def boundary_checks():
    # Integer sides are strictly clockwise and all other vertices lie to the right.
    for px, py, cx, cy in SIDES:
        side_values = [cx * (x - px) + cy * (y - py) for x, y in VERTICES]
        assert side_values.count(0) == 2 and sum(value < 0 for value in side_values) == 2
    assert min(x for x, _ in VERTICES) > -2 * VERTEX_UNIT
    assert max(x for x, _ in VERTICES) < 2 * VERTEX_UNIT
    assert square_range(-2, 3) == (0, 9)
    assert square_range(-2, 0) == (0, 4)
    assert square_range(-2, -1) == (1, 4)
    for i, j in ((-2, 0), (-1, -1), (0, 1), (1, -2)):
        for ni in (2 * i, 2 * i + 1):
            for nj in (2 * j, 2 * j + 1):
                assert (ni // 2, nj // 2) == (i, j)
    # An image equal to k/d belongs to floor index k; a closed test also adds k-1.
    assert (40 // 10, (40 - 1) // 10) == (4, 3)
    assert (-40 // 10, (-40 - 1) // 10) == (-4, -5)
    # The first box points to the second. Neither belongs to a full walk.
    lo, hi = first_range(0, 0, 8)
    assert lo // 80 == hi // 80 == 11
    assert one_step([(0, 0), (11, 0)], 8, False) == ([], [])
    intervals = FixedIntervals(3)
    assert intervals.multiply((-3, 1), (2, 5)) == (-2, 1)
    assert intervals.square((-3, 1)) == (0, 2)
    assert intervals.reciprocal((12, 20)) == (3, 6)
    entries = ((10, 11), (-3, 2), (12, 13))
    assert intervals.loewner(entries, False) == (15, -1, 19)
    assert intervals.loewner(entries, True) == (27, -1, 31)
    assert 660 * 50 == 33 * 1000
    assert 1351 * 50 < 33 * 2048 and 33 * 3 < 2 * 50
    print("boundary_checks=passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", choices=("trace", "matrix"))
    args = parser.parse_args()
    boundary_checks()
    if args.certificate == "trace":
        d = 512
        boxes, one = build_graph(8, d, False)
        graph = [sorted({end for mid in steps for end in one[mid]}) for steps in one]
        weight_function = trace_weights
    else:
        d = 1024
        boxes, _ = build_graph(1, d, True)
        graph = direct_graph(boxes, d)
        weight_function = matrix_weights

    print(f"certificate={args.certificate} vertices={len(boxes)} edges={sum(map(len, graph))}")
    fixed_box = fixed_point_index(d)
    index = boxes.index(fixed_box)
    assert index in graph[index]
    print(f"fixed_point_box={fixed_box} self_loop=verified")
    weights = weight_function(boxes, d)
    print(f"weight_min={min(weights)} weight_max={max(weights)}")
    if args.certificate == "trace":
        potential_certificate(graph, weights)
    else:
        path_certificate(graph, weights)


if __name__ == "__main__":
    main()
