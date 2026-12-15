"""Exact regression tests for the two local triple-contact models.

All scalar arithmetic is integral. The determinant calculations test the
residual norm and all pairwise resultants. The reflection test uses full
polynomial coefficients along several perturbed branches at infinity.
"""
from itertools import product, permutations


def check(x, msg):
    if not x:
        raise ArithmeticError(msg)


def det(m):
    n = len(m)
    out = 0
    for p in permutations(range(n)):
        value = 1
        for i, j in enumerate(p):
            value *= m[i][j]
            for z in p[i+1:]:
                if z < j:
                    value = -value
        out += value
    return out


def quadratic_resultant(x, y):
    a, b, c = x
    d, e, f = y
    return det([[a,b,c,0],[0,a,b,c],[d,e,f,0],[0,d,e,f]])


def check_odd_support():
    # det of multiplication by U*T^2 + V*A modulo T^3 - A*T - B.
    data = [(21,-4), (3,2), (-3,2)]
    for u, v in data:
        for a, b in product(range(-5, 6), range(-4, 5)):
            h = (u+v)*a
            m = [[v*a, u*b, 0], [0, h, u*b], [u, 0, h]]
            check(det(m) == u**3*b**2 + v*(u+v)**2*a**3, 'cubic norm')
    check([(u**3,v*(u+v)**2) for u,v in data] ==
          [(9261,-1156), (27,50), (-27,2)], 'three norm polynomials')
    check(27*2 != -27*50, 'infinity norm factors distinct')
    for pairs in (data[:1], data[1:]):
        qs = []
        for u,v in pairs:
            qs += [(u+v, v, v), (v, v, u+v)]
        for i, q in enumerate(qs):
            a,b,c=q
            check(b*b != 4*a*c and a*c, 'two simple finite roots')
            check(not quadratic_resultant(q, q), 'identical control')
            for other in qs[:i]:
                check(quadratic_resultant(q,other), 'no shared factors')


def plus(x, y):
    return [(x[i] if i<len(x) else 0)+(y[i] if i<len(y) else 0)
            for i in range(max(len(x),len(y)))]


def times(x, y):
    r = [0]*(len(x)+len(y)-1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            r[i+j] += a*b
    return r


def scale(k, x):
    return [k*y for y in x]


def check_infinite():
    passed = different = 0
    for t, a, tail in product((-3,-1,1,2,5), range(-6,9),
                              [(0,), (1,-2), (-3, 0, 5, -8)]):
        if not a or 2*a == 3*t*t:
            continue
        # At u=eps*t the graph is v=f(u)=u^3+... . Tangent coefficients
        # in v=b+a*u are B=f-u f', A=f'. In the affine Euclidean model
        # this is B*X + A*Y = 1. Reflect the incoming line at that mark.
        coeff = [0,0,0,1]+list(tail)
        f = [z*t**i for i,z in enumerate(coeff)]
        A = [i*z*t**(i-1) for i,z in enumerate(coeff) if i]
        B = [(1-i)*z for i,z in enumerate(f)]
        slope = [0,0,a]
        offset = plus(f, [0,0,0,-a*t])
        nn = plus(times(A,A),times(B,B))
        dot = plus(times(A,slope),times(B,offset))
        den = plus(nn,scale(-2,dot))
        num = plus(times(nn,slope),scale(-2,times(dot,A)))
        off = plus(times(nn,offset),scale(-2,times(dot,B)))
        check(not any(den[:4]+num[:6]+off[:7]) and den[4], 'orders at infinity')
        check(num[6]*(2*a-3*t*t) == den[4]*3*a*t*t, 'new leading slope')
        check(off[7] == t**3*den[4]-t*num[6], 'new leading offset')
        check(3*num[6]*t*t == a*(2*num[6]-3*t*t*den[4]), 'involution')
        different += int(num[6] != (6*t*t-a)*den[4])
        passed += 1
    check(different > 150, 'ordinary formula is not applicable at infinity')
    return passed


def check_discriminant():
    # The two sides have degree at most 3 in A and 6 in t.
    for t, a in product(range(-5,6),range(-7,8)):
        check(4*a**3-27*(t**3-a*t)**2 == (3*t*t-a)**2*(4*a-3*t*t),
              'residual cubic discriminant')
        check(4*(6*t*t-a)-3*t*t == 21*t*t-4*a, 'ordinary reflection')
        check(4*3*a*t*t-3*t*t*(2*a-3*t*t) == 3*t*t*(2*a+3*t*t),
              'infinity reflection')


if __name__ == '__main__':
    check_discriminant()
    check_odd_support()
    print('PASS both discriminant models, cubic norms, quartic coprimality,',
          check_infinite(), 'perturbed triple contacts at infinity')
