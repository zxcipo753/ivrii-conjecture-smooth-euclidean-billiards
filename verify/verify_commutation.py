"""Exact tests of confocal contact transport and the optical eigen equation.

Finite-field tests are reductions of the rational formulas, not real billiard
simulations or a proof of the classification of the two-mirror cases.
"""
from fractions import Fraction as F
from itertools import product
from random import Random

MOD = 1009
ROOTS = {x*x % MOD: x for x in range(1, MOD)}


def require(test, detail):
    if not test:
        raise ArithmeticError(detail)


def inv(x):
    return pow(x, -1, MOD)


def add(x, y):
    return tuple((a+b) % MOD for a, b in zip(x, y))


def mul(k, x):
    return tuple(k*a % MOD for a in x)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y)) % MOD


def act(matrix, x):
    return tuple(dot(row, x) for row in matrix)


def form_matrix(axes, t, kind):
    # In the conical case the vertex is the affine origin. In a cylinder
    # case two variables are passive. The last variable is homogeneous.
    n = len(axes)
    a = [[0]*(n+1) for _ in range(n+1)]
    for i, r in enumerate(axes):
        if r:
            a[i][i] = inv(r+t)
    if kind == 'parabolic':
        a[-1][-2] = a[-2][-1] = -inv(2)
        a[-1][-1] = (-t*inv(4)) % MOD
    elif kind != 'cone':
        a[-1][-1] = MOD-1
    return a


def discriminant(a, x, u):
    n = act(a, x)
    return (dot(u, n)**2-dot(u, act(a, u))*dot(x, n)) % MOD


def single(a, s, x, u):
    au = act(a, u)
    l = (s-dot(au, x))*inv(dot(au, u)) % MOD
    p = add(x, mul(l, u))
    n = act(a, p)
    require(dot(p, n) == 0 and dot(u, n) == s % MOD, 'intersection')
    normal = n[:-1]+(0,)
    out = add(u, mul(-2*s*inv(dot(n, normal)), normal))
    require(dot(u, u) == dot(out, out) and dot(n, out) == -s % MOD, 'reflection')
    return p, out, (dot(p, u)-dot(p, out)) % MOD


def on_same_line(x, y, v):
    diff = add(x, mul(-1, y))
    return all((a*d-b*c) % MOD == 0 for a, b in zip(diff, v)
               for c, d in zip(diff, v))


def check_family(axes, kind, rand):
    a, b = [form_matrix(axes, t, kind) for t in (2, 11)]
    count = bad = 0
    for _ in range(2000):
        x = tuple(rand.randrange(MOD) for _ in axes)+(1,)
        u = tuple(rand.randrange(MOD) for _ in axes)+(0,)
        r, s = discriminant(a, x, u), discriminant(b, x, u)
        if not dot(u, u) or r not in ROOTS or s not in ROOTS:
            continue
        try:
            for sa, sb in product((ROOTS[r], -ROOTS[r]), (ROOTS[s], -ROOTS[s])):
                p, v, ap = single(a, sa, x, u)
                r0, w, ar = single(b, sb, x, u)
                require(discriminant(a, r0, w) == r and discriminant(b, p, v) == s,
                        'confocal invariant')
                q, z, aq = single(b, sb, p, v)
                h, zz, ah = single(a, sa, r0, w)
                require(z == zz and on_same_line(q, h, z), 'interchange')
                require((ap+aq-ar-ah) % MOD == 0, 'signed action')
                p0, v0, ap0 = single(a, -sa, p, v)
                require(p0 == p and v0 == u and (ap+ap0) % MOD == 0, 'inverse')
                _, z0, _ = single(b, -sb, p, v)
                bad += int(z != z0)
                count += 1
        except ValueError:  # A zero denominator at an exceptional finite-field point.
            continue
        if count >= 200:
            break
    require(count >= 200 and bad >= 180, 'insufficient nonsingular tests')
    return count


def check_eigen():
    # S=diag(1,2,0), lambda=3. Solve v_1^2/2+2v_2^2=1
    # by rational parametrization from (1,1/2).
    for t in map(F, range(-8, 9)):
        dx = -(1+2*t)/(F(1, 2)+2*t*t)
        u, v = 1+dx, F(1, 2)+t*dx
        a, b = u/2, 2*v
        require(a*u+b*v == 1, 'secular equation')
        require(a+u == 3*a and 2*(b+v) == 3*b, 'optical equation')
        require(3*(u*u/4+2*v*v) == 1+a*a+b*b, 'simple multiplier')
        require(3*(a*a+b*b/2) == 1+a*a+b*b, 'dual section')
    # Independent shears can lose and then restore proportionality.
    det = lambda x, y: x[0]*y[1]-x[1]*y[0]
    x, y = (2, 3), (4, 6)
    z = (x[0]+y[0], 2*x[1]+y[1])
    require(not det(x, y) and det(x, z) and not det(x, (z[0]-2, z[1]-6)),
            'two-shear control')


def main():
    rand = Random(8137)
    total = sum(check_family(axes, kind, rand) for axes, kind in (
        ((3, 7, 19), 'ellipsoid'), ((1, 1, 1), 'sphere'),
        ((2, 5, -31), 'cone'), ((2, 7, 0), 'parabolic'),
        ((1, 3, 0, 0), 'cylinder')))
    check_eigen()
    print('PASS:', total, 'finite-field oriented interchanges with action, optical eigen identities.')


if __name__ == '__main__':
    main()
