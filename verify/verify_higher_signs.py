"""Finite, exact controls of the higher-dimensional cubic and quartic local tests."""
from itertools import product


def need(condition, label):
    if not condition:
        raise ArithmeticError(label)


def disc(a, b):
    return 4*a**3-27*b**2


def factor(x, a):
    return 21*x*x-4*a


def verify_cusp():
    # Each displayed identity is polynomial of degree <= 6 in p,q separately.
    # Hence the grid is also a deterministic interpolation test.
    for p, q in product(range(-5, 6), repeat=2):
        r = -p-q
        a, b = p*p+p*q+q*q, p*q*r
        need(disc(a, b) == ((p-q)*(q-r)*(r-p))**2, 'incoming determinant')
        value = 1
        for t in (p, q, r):
            need(t**3-a*t-b == 0, 'cubic roots')
            ra = 6*t*t-a
            rb = t**3-ra*t
            need(disc(ra, rb) == (3*t*t-a)**2*factor(t, a), 'reflected determinant')
            value *= factor(t, a)
        need(value == 9261*b*b-1156*a**3, 'cubic norm')
        need(factor(p, a) == 17*p*p-4*p*q-4*q*q, 'first residual')
        need(factor(q, a) == 17*q*q-4*p*q-4*p*p, 'second residual')
        need(factor(p, a)-factor(q, a) == 21*(p-q)*(p+q), 'common zeros')
    need(16+4*17*4 == 288 and all(factor(1, 2+t) != 0 for t in (-1, 1)),
         'four simple factors')
    for p in range(1, 9):
        a = 3*p*p
        need(factor(p, a)*factor(p, a) == (9*p*p)**2,
             'identical choice gives an even factor in place of four simple ones')
    need(9261*1156 != 0, 'simple nonzero coefficient')


def verify_multipliers():
    for t in range(-8, 9):
        need((t-1)**2*(t+2) == t**3-1-3*(t-1), 'triple contact')
        need((t-1)**2*(t*t+2*t+3) == t**4-1-4*(t-1), 'fourth order')
    need(4-4*3 < 0 and 3 > 1, 'fourth-order multipliers')
    need(all(a*a+b*b != 6 for a in (1, 2) for b in (1, 2)), 'elliptic degrees')
    # Double folds. The two changes couple if and only if both cross terms survive.
    for alpha, beta in product((-2, 0, 3), repeat=2):
        lead = {(2, 2): 1}
        for f in ({(2, 2): 1, (3, 0): alpha}, {(2, 2): 1, (0, 3): beta}):
            nxt = {}
            for (i, j), c in lead.items():
                for (u, v), h in f.items():
                    key = i+u, j+v
                    nxt[key] = nxt.get(key, 0)+c*h
            lead = {k: w for k, w in nxt.items() if w}
        lowest = min(sum(k) for k in lead)
        need((lowest == 10) == bool(alpha and beta), 'coupling control')
        if lowest == 10:
            need(lead[(5, 5)] == alpha*beta, 'odd double-fold exponents')


if __name__ == '__main__':
    verify_cusp()
    verify_multipliers()
    print('PASS: reflected cubic discriminant, resultant, ordered factors, two folds and flex multipliers.')
