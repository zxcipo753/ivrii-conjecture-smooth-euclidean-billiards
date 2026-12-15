"""Exact regression tests for the action and its square-class obstruction.

These finite tests check the algebra used in PROOF.md and the local
ramification example in FAILURE_MEMO.md. They do not decide Ivrii's
conjecture. Standard library only. Assertions remain active under -O.
"""
from fractions import Fraction as Q


def require(value, message):
    if not value:
        raise ArithmeticError(message)


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def scale(a, c):
    return tuple(x*c for x in a)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def reflect(w, n):
    nn = dot(n, n)
    require(nn > 0, 'zero normal')
    return sub(w, scale(n, Q(2)*dot(w, n)/nn))


def check_cycle(points, length):
    n = len(points)
    chord = [sub(points[(j+1) % n], points[j]) for j in range(n)]
    u = [scale(x, Q(1)/t) for x, t in zip(chord, length)]
    require(all(dot(v, v) == 1 for v in u), 'non-unit vector')
    normal = [sub(u[j-1], u[j]) for j in range(n)]
    for i in range(n):
        require(reflect(u[i-1], normal[i]) == u[i], 'bad reflection')
        w = chord[i]
        accum = Q()
        for j in range(i, i+n):
            accum += dot(w, chord[j % n])
            w = reflect(w, normal[(j+1) % n])
        require(w == chord[i], 'monodromy on central vector')
        require(accum == sum(length)*length[i], 'extraction identity')
        if sum(length):
            require((accum/sum(length))**2 == dot(chord[i], chord[i]),
                    'squared chord')
        else:
            require(accum == 0 and dot(chord[i], chord[i]) > 0,
                    'zero-action control')


def check_finite_instances():
    check_cycle([(0, 0), (3, 0), (3, 4)], [3, 4, 5])
    check_cycle([(0, 0, 0), (3, 0, 0), (3, 4, 0), (0, 4, 4),
                 (0, 0, 4)], [3, 4, 5, 4, 4])


def check_null_identities():
    for x in range(1, 11):
        for y in range(-5, 0):
            for rr in (1, 4, 25):
                require((x-y)*(Q(rr, x)-Q(rr, y)) == -Q(rr*(x-y)**2, x*y),
                        'circle factorization')
    # Real curve in null coordinates X=(1+z)^2, Y=(1+1/z)^2.
    # For z on the complex unit circle Y=conjugate(X).
    # At z=0 the coefficient of z^2 in q=(X-b)/Y is 1-b.
    for z in [Q(1, j) for j in range(2, 16)]:
        X, Y = (1+z)**2, (1+1/z)**2
        slope = 2*(1+z)/(-2*(1+1/z)/z**2)
        require(slope == -z**3, 'tangent slope')
        for b in (0, -1, 3, Q(1, 2)):
            q = (X-b)/Y
            require(q == z*z*(1-b/(1+z)**2), 'even ramification')
            q2 = slope*slope/q
            require(q2 == z**4/(1-b/(1+z)**2), 'reflected slope')
            require(X-q2*Y == X-z**2*X**2/(X-b), 'reflected intercept')
    # Formal numerator of q after the unit denominator (1+z)^2 is cleared.
    for b in (0, 1, 2):
        coeff = [0, 0, 1-b, 2, 1]
        require(next(i for i, c in enumerate(coeff) if c) ==
                (3 if b == 1 else 2), 'ramification order or negative control')


if __name__ == '__main__':
    check_finite_instances()
    check_cycle([(0, 0), (3, 0), (3, 2), (0, 2)], [3, -2, -3, 2])
    check_null_identities()
    print('PASS: action recovery, zero-action control, circle, and ramification identities.')
