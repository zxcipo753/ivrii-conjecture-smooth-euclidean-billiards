"""Direct Taylor iteration at a two-bounce orbit traversed twice.

This calculation uses the Cartesian reflection law in two independent
chord coordinates. It does not use the stationary perimeter reduction.
The examples are finite, including nonidentical mirrors and a negative
cubic coefficient. All arithmetic is rational.
"""
from fractions import Fraction as Q

ORDER = 7


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


class Jet(dict):
    """Polynomials in two variables modulo terms of degree greater than seven."""

    def __init__(self, coeffs=0):
        if not isinstance(coeffs, dict):
            coeffs = {(0, 0): coeffs}
        super().__init__((ij, Q(c)) for ij, c in coeffs.items() if c)

    def __add__(self, other):
        result = dict(self)
        for ij, c in Jet(other).items():
            result[ij] = result.get(ij, 0) + c
        return Jet(result)

    __radd__ = __add__

    def __neg__(self):
        return Jet({ij: -c for ij, c in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        result = {}
        rhs = Jet(other)
        for (i, j), c in self.items():
            for (k, l), d in rhs.items():
                if i+j+k+l <= ORDER:
                    ij = i+k, j+l
                    result[ij] = result.get(ij, 0) + c*d
        return Jet(result)

    __rmul__ = __mul__


def evaluate(coeffs, x):
    v = Jet()
    for c in reversed(coeffs):
        v = v*x + c
    return v


def graph(t, seventh=0, eighth=0):
    return [0, 0, Q(1, 2), t/6, Q(1, 8), 13*t/120,
            Q(1, 16)+t*t/24, seventh, eighth]


def step(a, b, lower, upper):
    # Reflect at the upper graph (b,1-g(b)). Interchange the two
    # graphs by flipping the vertical coordinate after each step.
    h = 1 - evaluate(upper, b)
    x, y = b-a, h-evaluate(lower, a)
    slope = -evaluate([i*c for i, c in enumerate(upper)][1:], b)
    rx = (1-slope*slope)*x + 2*slope*y
    ry = 2*slope*x + (slope*slope-1)*y
    check(ry.get((0, 0)) == -1, "wrong direction or singular intersection")

    def det(z):
        return (z-b)*ry - (evaluate(lower, z)-h)*rx

    z = Jet()
    for degree in range(1, ORDER+1):
        # Derivative of det in z at the central orbit is -1.
        z += Jet({ij: c for ij, c in det(z).items() if sum(ij) == degree})
    check(not det(z), "intersection residual")
    return z


def iterate(f, g):
    a = x = Jet({(1, 0): 1})
    b = y = Jet({(0, 1): 1})
    for _ in range(4):
        a, b = b, step(a, b, f, g)
        f, g = g, f
    return a-x, b-y


def main():
    for t in (Q(1), Q(-2), Q(2, 3)):
        f = graph(t)
        g = graph(1/t)
        if t != 1:
            f[-2:] = [Q(2, 11), Q(1, 5)]
            g[-2:] = [Q(-7, 3), Q(1, 17)]
        u, v = iterate(f, g)
        check(all(sum(i) == 7 for i in set(u) | set(v)), "unexpected low term")
        check((u.get((4, 3)), v.get((3, 4))) == (Q(16, 9), Q(-16, 9)),
              "mixed coefficients")
    f = graph(Q(1))
    g = list(f)
    g[3] = 0
    u, v = iterate(f, g)
    check(min(map(sum, set(u) | set(v))) == 3, "cubic control")
    print("PASS: three bivariate seventh-order returns, mixed terms and cubic control.")


if __name__ == "__main__":
    main()
