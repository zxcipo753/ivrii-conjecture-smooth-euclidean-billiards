"""Rational controls for the ordered-map and transverse-section calculations.

Uses integer/Fraction arithmetic only. Avoids numerical sampling in the
polynomial checks by testing finite generating grids or the stated examples.
"""
from fractions import Fraction as F
from itertools import product


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def add(*xs):
    return tuple(sum(col) for col in zip(*xs))


def scale(k, x):
    return tuple(k*a for a in x)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def form(a, x):
    return tuple(dot(row, x) for row in a)


def diag(*xs):
    return tuple(tuple(F(a) if i == j else F(0) for j in range(len(xs)))
                 for i, a in enumerate(xs))


def pairing(a, x, p):
    return dot(x, form(a, p))


def reflect(a, g, x, p, sign=1):
    kp = form(g, form(a, p))
    d = pairing(a, p, kp)
    e = pairing(a, kp, kp)
    ell, n = pairing(a, x, p), pairing(a, x, kp)
    check(d, 'isotropic normal in control')
    return add(x, scale(-2*ell/d, kp), scale(sign*(2*e*ell/d**2-2*n/d), p))


def cone_points():
    for i, j in product((-3, -1, 0, 2, 5), repeat=2):
        d = F(1+i*i+j*j)
        yield (2*i/d, 2*j/d, (1-i*i-j*j)/d, F(1))


def parabola_points():
    for i, j in product((-3, -1, 0, 2, 5), repeat=2):
        yield tuple(map(F, (i, j, i*i+j*j, 1)))


def check_chord(a, g, points, h=None):
    pts = list(points)
    bad = 0
    for x, p in product(pts, repeat=2):
        check(not pairing(a, p, p), 'point outside quadric')
        y = reflect(a, g, x, p)
        check(not pairing(a, y, y), 'reflection equation')
        check(pairing(a, y, p) == -pairing(a, x, p), 'flipped pairing')
        check(reflect(a, g, y, p) == x, 'inverse map')
        if h is not None:
            check(dot(h, y) == -dot(h, x), 'proportional factor')
        if pairing(a, reflect(a, g, x, p, -1), p) == -pairing(a, x, p):
            bad += bool(pairing(a, reflect(a, g, x, p, -1), reflect(a, g, x, p, -1)))
    check(bad, 'wrong sign not detected')


def check_degenerate():
    # D - B = t (y+t/4) on a parabola.
    a = ((F(1), 0, 0, 0), (0, F(1), 0, 0),
         (0, 0, 0, -F(1, 2)), (0, 0, -F(1, 2), 0))
    g = diag(1, 1, 1, 0)
    check_chord(a, g, parabola_points())
    for x0, y0, z0, t in product(range(-2, 3), repeat=4):
        p = x0, y0, z0, t
        d = pairing(a, p, form(g, form(a, p)))
        check(d-pairing(a, p, p) == t*(z0+F(t, 4)), 'parabolic splitting')
    for p, q in product(range(-7, 8), repeat=2):
        check((1+4*p*p)*(1+4*q*q)-(1+4*p*q)**2 == 4*(p-q)**2,
              'residual product')


def check_exchange():
    # Real split D-B=(t+z/2)(t-z/2). The exchanged singular cones
    # have no real regular points. A genuine obstruction without reality.
    b, g = diag(1, 1, F(1, 2), -1), diag(1, 1, 1, 0)
    h, j = (0, 0, F(1, 2), 1), (0, 0, -F(1, 2), 1)
    pts = []
    for i, k in product(range(-2, 3), repeat=2):
        r = F(i*i)+F(k*k, 2)
        p = (1-r, 2*i, 2*k, 1+r)
        check(not pairing(b, p, p), 'ellipsoid parameterization')
        pts.append(p)
    for x, p in product(pts, repeat=2):
        y = reflect(b, g, x, p)
        ell = pairing(b, x, p)
        first = dot(h, p)*dot(h, y)-ell/4
        second = dot(j, x)*dot(j, p)+ell/4
        check(first == -(dot(h, p)/dot(j, p))**2*second, 'singular pair')
        check(pairing(b, p, p)+2*dot(h, p)**2 ==
              p[0]**2+p[1]**2+(p[2]+p[3])**2, 'semidefinite cone')


def check_shift():
    # T^j on diagonal infinitesimals sends indices (0,1) to (j,j+1).
    for x, p in product(range(-3, 4), repeat=2):
        for sign in (-1, 1):
            q, r = x, p
            for i in range(32):
                j = i*sign
                check((q, r) == (x+j*(p-x), p+j*(p-x)), 'unipotent shift')
                check((j, j+1) != (1, 0), 'crossed Segre pair')
                if sign > 0:
                    q, r = r, 2*r-q
                else:
                    q, r = 2*q-r, q
    for e, k in product((1, 2), range(1, 8)):
        a, b = e, e
        for i in range(1, 101):
            a, b = b, 2*b-a+k
            check(b == e+k*i*(i+1)//2 and b > e, 'quadratic growth')


def main():
    check_chord(diag(1, 1, 1, -1), diag(1, 1, 1, 0), cone_points(), (0, 0, 0, 1))
    check_chord(diag(1, 1, 1, -1), diag(1, 1, 1, 1), cone_points(), (0, 0, 0, 1))
    check_degenerate()
    check_exchange()
    check_shift()
    print('PASS: ordered chord, inverse, rank-three sections, real split and exchanged cones, shifts.')


if __name__ == '__main__':
    main()
