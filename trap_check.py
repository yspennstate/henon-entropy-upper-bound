"""Exact check that F(S) is contained in S for the Henon map F(x, y) = (7/5 + 3y/10 - x^2, x).

S is the quadrilateral with vertices, in clockwise order,
(-931/500, 49/25), (231/125, 931/1500), (1743/1000, -49/75), (-371/250, -7/3).
Each edge p -> q is mapped by F to a parabolic arc t -> F(p + t(q - p)), 0 <= t <= 1. For every side r -> s of S
the function g(t) = det(s - r, F(p + t(q - p)) - r) is a quadratic polynomial in t, and S is the set where all
four such determinants are <= 0. The script computes the maximum of each g on [0, 1] in exact rational
arithmetic and reports the largest of the sixteen maxima. F(boundary of S) lies in S when it is <= 0, and
then F(S) lies in S, since F is a homeomorphism of the plane and S is convex.

It also checks that the two fixed points of F are (x, x) with 10x^2 + 7x - 14 = 0, that the one with x > 0
lies in the interior of S and that the one with x < 0 lies outside S.
"""
from fractions import Fraction as Fr
import math

a, b = Fr(7, 5), Fr(3, 10)
S = [(Fr(-931, 500), Fr(49, 25)), (Fr(231, 125), Fr(931, 1500)),
     (Fr(1743, 1000), Fr(-49, 75)), (Fr(-371, 250), Fr(-7, 3))]


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def sides():
    return [(S[i], S[(i + 1) % 4]) for i in range(4)]


def side_values(z):
    return [det((s[0] - r[0], s[1] - r[1]), (z[0] - r[0], z[1] - r[1])) for r, s in sides()]


def quad_max_on_unit(c0, c1, c2):
    """max of c0 + c1 t + c2 t^2 over 0 <= t <= 1, exactly."""
    cands = [Fr(0), Fr(1)]
    if c2 != 0:
        t = -c1 / (2 * c2)
        if 0 < t < 1:
            cands.append(t)
    return max(c0 + c1 * t + c2 * t * t for t in cands)


def main():
    # convexity and clockwise orientation of S
    for i in range(4):
        p, q, r = S[i], S[(i + 1) % 4], S[(i + 2) % 4]
        assert det((q[0] - p[0], q[1] - p[1]), (r[0] - q[0], r[1] - q[1])) < 0, "not clockwise convex"
    worst = None
    for p, q in sides():
        dx, dy = q[0] - p[0], q[1] - p[1]
        # x(t) = p0 + dx t, y(t) = p1 + dy t; F = (a + b y - x^2, x)
        X0, X1, X2 = a + b * p[1] - p[0] ** 2, b * dy - 2 * p[0] * dx, -dx * dx
        Y0, Y1, Y2 = p[0], dx, Fr(0)
        for r, s in sides():
            ex, ey = s[0] - r[0], s[1] - r[1]
            # det(e, F - r) = ex (Fy - r1) - ey (Fx - r0)
            c0 = ex * (Y0 - r[1]) - ey * (X0 - r[0])
            c1 = ex * Y1 - ey * X1
            c2 = ex * Y2 - ey * X2
            m = quad_max_on_unit(c0, c1, c2)
            worst = m if worst is None or m > worst else worst
    print("largest value of a side function on F(boundary of S):", worst, "=", float(worst))
    ok_trap = worst <= 0
    # fixed points: x = a + b x - x^2  ->  x^2 + (1 - b) x - a = 0  ->  10x^2 + 7x - 14 = 0
    disc = 49 + 4 * 10 * 14
    xs = [(-7 + math.sqrt(disc)) / 20, (-7 - math.sqrt(disc)) / 20]
    # exact sign tests with rational brackets around each root
    def in_S_bracket(lo, hi):
        vals_lo = side_values((lo, lo))
        vals_hi = side_values((hi, hi))
        return all(v < 0 for v in vals_lo + vals_hi)

    def out_S_bracket(lo, hi):
        return any(v > 0 for v in side_values((lo, lo))) and any(v > 0 for v in side_values((hi, hi)))

    f = lambda x: 10 * x * x + 7 * x - 14
    lo_p, hi_p = Fr(883, 1000), Fr(884, 1000)
    lo_m, hi_m = Fr(-1584, 1000), Fr(-1583, 1000)
    assert f(lo_p) * f(hi_p) < 0 and f(lo_m) * f(hi_m) < 0
    plus_inside = in_S_bracket(lo_p, hi_p)
    # outside: the same side is positive on the whole segment between the two bracket points (linear in x)
    minus_outside = any(side_values((lo_m, lo_m))[k] > 0 and side_values((hi_m, hi_m))[k] > 0 for k in range(4))
    print("fixed points x =", xs)
    print("q+ in the interior of S:", plus_inside, "; q- outside S:", minus_outside)
    ok = ok_trap and plus_inside and minus_outside
    print("RESULT", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
