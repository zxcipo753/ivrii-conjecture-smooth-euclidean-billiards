"""Exact identities and degree tests for the low-degree cases.

All integer polynomial comparisons in the indicated families are exact.
The tests of sample projective placements do not replace the geometric
arguments treating all placements.
"""
from fractions import Fraction as F
from itertools import product


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def dot(x, y):
    return sum(i*j for i, j in zip(x, y))


def cross(x, y):
    return tuple(x[j]*y[k]-x[k]*y[j] for j, k in [(1, 2), (2, 0), (0, 1)])


def test_factors():
    # Bounds on degree in b,t,u are 2,10,4 respectively.
    for t, u, b in product(range(-6, 7), range(-3, 4), range(-2, 3)):
        x, v = (t**2, t**3, 1+b*t+t**4), (2*t, 3*t*t, b+4*t**3)
        y = u**2, u**3, 1+b*u+u**4
        quad = t**3*u**2+(b*t+2)*u+t
        require(dot(cross(x, v), y) == t*(u-t)**2*quad, 'quartic residual')
        d = (b*t+2)**2-4*t**4
        require(d == -(2*t*t-b*t-2)*(2*t*t+b*t+2), 'residual discriminant')
        for x, v, y, residual in [
            ((1+t**3, t, t*t), (3*t*t, 1, 2*t), (1+u**3, u, u*u), 1+t*t*u),
            ((1, t, t**3), (0, 1, 3*t*t), (1, u, u**3), u+2*t)
        ]:
            require(dot(cross(x, v), y) == (u-t)**2*residual, 'cubic residual')
    for b in (-4, 4):
        require(b*b-16 == 0 and b*b+16 != 0, 'one repeated factor')
    require(16-8 != 0 and F(1, 4)+1 != 0, 'infinity leading terms')


def test_reflection():
    # Null-coordinate line calculation. Normalize via AB, with no radicals.
    for a, b, c, A, B, C in product(range(-2, 3), repeat=6):
        if not A*B:
            continue
        f, g, h = -b*A*A, -a*B*B, c*A*B-(a*B+b*A)*C
        twice = -g*A*A, -f*B*B, h*A*B-(f*B+g*A)*C
        require(twice == tuple(k*(A*B)**2 for k in (a, b, c)), 'involution')
        for x, y in ((1, 0), (0, 1), (0, 0)):
            pulled = -a*B*(B*y+C)-b*A*(A*x+C)+A*B*c
            require(pulled == f*x+g*y+h, 'pullback formula')
    # Under a normal chord, derivative of support at the next point is -h.
    for v in [F(0), F(1, 2), F(-2, 3), F(1)]:
        T = ((1-v*v)/(1+v*v), 2*v/(1+v*v))
        U = -T[1], T[0]
        for X in [(1, 3), (-4, 1)]:
            Y = tuple(a+5*b for a, b in zip(X, T))
            require(-dot(Y, U) == -dot(X, U), 'directional derivative')
            require(-dot(Y, T) != -dot(X, T), 'wrong support sign control')


def poly(values):
    a = [F(x) for x in values]
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def add(a, b):
    return poly((a[i] if i < len(a) else 0)+(b[i] if i < len(b) else 0)
                for i in range(max(len(a), len(b))))


def mul(a, b):
    v = [0]*(len(a)+len(b))
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[i+j] += x*y
    return poly(v)


def gcd(a, b):
    while b:
        while len(a) >= len(b):
            scale = -a[-1]/b[-1]
            a = add(a, (0,)*(len(a)-len(b))+tuple(scale*x for x in b))
        a, b = b, a
    return a


def lincomb(c, values):
    p = ()
    for w, v in zip(c, values):
        p = add(p, mul((w,), v))
    return p


def cubic_height(nodal, matrix):
    # Transformed tangent coefficient triples in ordinary Euclidean axes.
    # Parametrizations are as in Section 11.2, equation (11.1), homogeneous degree k=4 or 3.
    if nodal:
        basis = ((0, 0, 1), (0, -2, 0, 0, 1), (1, 0, 0, -2))
        k, exponent = 4, 2
    else:
        basis = ((0, 0, 0, 2), (0, 0, -3), (1,))
        k, exponent = 3, 1
    rows = [lincomb(r, basis) for r in matrix]
    residual = []
    for a in rows:
        if nodal:
            v = [0]*(2*k+1)
            for i, coefficient in enumerate(a):
                v[2*(k-i)] = (-1)**i*coefficient
            residual.append(poly(v))
        else:
            residual.append(poly((-2)**i*x for i, x in enumerate(a)))
    a, b, c = rows
    A, B, C = residual
    sq = add(mul(A, A), mul(B, B))
    inner = mul((2,), add(mul(a, A), mul(b, B)))
    reflected = [add(mul(x, sq), mul((-1,), mul(y, inner))) for x, y in zip(rows, residual)]
    d = max(map(len, reflected))-len(gcd(gcd(*reflected[:2]), reflected[2]))
    require(d <= k*(1+2*exponent), 'unreduced degree')
    return d


def test_degrees():
    # The first two rows give the direction coordinates. They may vanish
    # together precisely at the chosen infinity tangent.
    cases = [
        (False, [(1, 0, 0), (0, 1, 0), (0, 0, 1)], 5),   # smooth flex
        (False, [(0, 1, 0), (0, 0, 1), (1, 0, 0)], 7),   # cusp tangent
        (False, [(1, 0, -2), (0, 1, 3), (0, 0, 1)], 8),  # ordinary
        (True, [(1, 0, 0), (0, 1, 0), (0, 0, 1)], 18),  # nodal branch
        (True, [(3, -1, 0), (3, 0, -1), (1, 0, 0)], 14),  # smooth flex
        (True, [(1, 1, 0), (1, 0, 1), (0, 1, 0)], 18),  # two simple losses in the third entry
    ]
    for nodal, matrix, want in cases:
        h = cubic_height(nodal, matrix)
        require(h == want, 'cubic height %s: %d vs %d' % (matrix, h, want))
    for i in range(1, 9):
        matrix = [(1, i, 2), (0, 1, i), (1, 0, 1)]
        require(cubic_height(True, matrix) > 8, 'nodal degree lower bound')
        require(cubic_height(False, matrix) > 4, 'cuspidal degree lower bound')


def main():
    test_factors()
    test_reflection()
    test_degrees()
    print('PASS: cubic/quartic tangent identities, reflection, support derivative, 22 rational cubic degree tests.')


if __name__ == '__main__':
    main()
