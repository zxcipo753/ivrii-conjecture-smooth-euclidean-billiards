"""Exact finite controls for the transfer calculation, using only the standard library.

Ranks are computed modulo a prime, giving lower bounds over Q. Kernel vectors
supply the expected upper bounds. This does not test the general geometry.
"""
from fractions import Fraction as F
from itertools import product
from math import comb


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def rank(rows, prime=1000003):
    pivots = {}
    for row in rows:
        row = [a % prime for a in row]
        while any(row):
            k = next(i for i, a in enumerate(row) if a)
            if k not in pivots:
                inv = pow(row[k], -1, prime)
                pivots[k] = [a*inv % prime for a in row]
                break
            row = [(a-b*row[k]) % prime for a, b in zip(row, pivots[k])]
    return len(pivots)


def graph_constraints(n, r):
    # B is diagonal with an r by r identity block. Index A by pairs.
    b = lambda i, j: int(i == j and i < r)
    for l, i, j, k in product(range(n), repeat=4):
        row = [0]*(n*n)
        for x, y, c in ((l, i, b(j, k)), (i, l, -b(j, k)),
                        (l, j, b(i, k)), (i, j, -b(l, k)),
                        (l, k, b(i, j)), (i, k, -b(l, j))):
            row[x*n+y] += c
        check(sum(row[i*n+i] for i in range(r)) == 0, 'scalar multiple of B')
        if any(row):
            yield row


def check_graph():
    for n in range(2, 8):
        for r in range(1, n+1):
            k = n*n-rank(graph_constraints(n, r))
            if r == 1:
                check(k > 1, 'rank-one negative control')
            else:
                check(k == 1, 'equations for A')


def check_cusp():
    # t=1 suffices by the weighted homogeneity. The normalized pencil is
    # A=3+x, B=-2-x. Reflection sends x to -x.
    for w in range(2, 101):
        terms = [(i, (w-2*i)//3) for i in range(w//2+1) if (w-2*i) % 3 == 0]
        rows = []
        for p in range(1, w//2+1, 2):
            row = []
            for i, j in terms:
                c = sum(comb(i, k)*3**(i-k)*comb(j, p-k)*2**(j-p+k)*(-1)**j
                        for k in range(max(0, p-j), min(p, i)+1))
                row.append(c)
            rows.append(row)
        check(rank(rows) == len(terms), 'cusp weight '+str(w))
    for t, x in product(range(-5, 6), repeat=2):
        a, b = 3*t*t+x, -2*t**3-t*x
        check(4*a**3-27*b**2 == x*x*(9*t*t+4*x), 'cusp order')
    for r, w in product(range(1, 15), range(0, 45)):
        check(4*F(r, 9)+F(w, 6) > 0, 'odd coefficient')


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def diff(x, y):
    return tuple(a-b for a, b in zip(x, y))


def check_ruling():
    # A(T)=(1,T) in null coordinates. Coefficients of det(A(T),x+Ty).
    quotient = [[0, 1, 0, 0], [-1, 0, 0, 1], [0, 0, -1, 0]]
    check(rank(quotient) == 3 and all(dot(z, (1, 0, 0, 1)) == 0
                                     for z in quotient), 'normal quotient')
    for t, s in product(map(F, (-3, -1, 1, 2, 4)), repeat=2):
        y = (1, s)
        y1 = (s/t, t)
        check(y1[0]*y1[1] == y[0]*y[1], 'length')
        check(y1[1]/y1[0] == t*t/s, 'second root')
        check(y1[1]-t*y1[0] == -(y[1]-t*y[0]), 'transverse sign')
        for v in (y, y1):
            z = [dot(r, (-t*v[0], -t*v[1], v[0], v[1])) for r in quotient]
            for root in (t, v[1]/v[0]):
                check(dot(z, (1, root, root**2)) == 0, 'two roots')


def check_bitangent():
    # Twisted cubic dual H_s has equation X_0+sX_1+s^2 X_2=s^3.
    n = lambda s: (1, s, s*s)
    dn = lambda s: (0, 1, 2*s)
    point = lambda s, t: (s*s*t, -s*s-2*s*t, 2*s+t)
    for s, t in product(range(-4, 5), repeat=2):
        if s == t:
            continue
        p, q = point(s, t), point(t, s)
        v = diff(p, q)
        check(dot(n(s), p) == s**3 and dot(dn(s), p) == 3*s*s, 'first flat')
        check(dot(n(s), v) == dot(n(t), v) == 0, 'simultaneous tangency')
        check(dot(dn(s), v) and dot(dn(t), v), 'ordinary tangency')
        check(dot(n(s), n(t)) and dot(v, v), 'coupled distinct contacts')
        m2 = dot(n(s), n(s))
        # V for a non-unit normal has the same displayed numerator divided by m2.
        a = 3*s*s-dot(dn(s), p)
        b = dot(n(s), p)-s**3
        vel = tuple(F(a*i+b*j, m2) for i, j in zip(n(s), dn(s)))
        check(not any(vel), 'rolling fixes the first contact')
        dv = tuple(F(-dot(dn(s), v)*i+dot(n(s), v)*j, m2)
                   for i, j in zip(n(s), dn(s)))
        check(dot(v, dv) == 0 and dot(n(t), dv), 'second fold changes')
    check(dot((1, 0), (0, 1)) == 0, 'orthogonality control')


def main():
    check_graph()
    check_cusp()
    check_ruling()
    check_bitangent()
    print('PASS: graph constraints to dimension 7, cusp through weight 100, ruling, dual twisted cubic.')


if __name__ == '__main__':
    main()
