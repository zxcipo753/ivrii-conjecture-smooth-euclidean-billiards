"""Exact moving-mirror interchange with two nonalgebraic labels.

Compute in Q[e]/(e^6). The first mirror is a cone over an exponential
profile, extended by a fourth passive coordinate. The second has squared
radius in the three active coordinates exponential in the fourth. Their
contact flat and tangent isometries both move. No use of numerical optics.
"""
from fractions import Fraction as F
from math import factorial
from itertools import product

D = 6


def require(value, description):
    if not value:
        raise ArithmeticError(description)


class S:
    def __init__(self, x):
        if isinstance(x, S):
            self.a = x.a
        elif isinstance(x, (int, F)):
            self.a = (F(x),) + (F(0),)*(D-1)
        else:
            self.a = tuple(map(F, x))
            require(len(self.a) == D, 'series width')

    def __add__(self, other):
        return S(i+j for i, j in zip(self.a, S(other).a))

    __radd__ = __add__

    def __neg__(self):
        return S(-i for i in self.a)

    def __sub__(self, other):
        return self + -S(other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        b = S(other).a
        return S(sum(self.a[i]*b[j-i] for i in range(j+1)) for j in range(D))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = S(other).a
        q = []
        for j in range(D):
            q.append((self.a[j]-sum(q[i]*b[j-i] for i in range(j)))/b[0])
        return S(q)

    def __rtruediv__(self, other):
        return S(other)/self

    def __eq__(self, other):
        return self.a == S(other).a

    def derivative(self):
        return S([j*self.a[j] for j in range(1, D)]+[0])


e = S([0, 1]+[0]*(D-2))


def exp(a):
    return S(a**j/F(factorial(j)) for j in range(D))


def mul(c, x):
    return tuple(c*i for i in x)


def add(x, y):
    return tuple(i+j for i, j in zip(x, y))


def sub(x, y):
    return tuple(i-j for i, j in zip(x, y))


def dot(x, y):
    return sum(i*j for i, j in zip(x, y))


def turn(n, x):
    return sub(x, mul(2*dot(n, x)/dot(n, n), n))


def along(x, n):
    return not any(dot(n, tuple(i.derivative() for i in x)).a[:-1])


def run():
    tested = failed_wrong_model = changed_action = 0
    for r0, s0, a0, speed in product((1, -2, 3), (-1, 0, 1, 2, 4), (1, 3), (-1, 2)):
        origin = tuple(map(S, (3, -2, 5, -8)))
        s, r, f = s0+speed*e, r0+2*e, a0*exp(speed)
        radial = (S(1), s, f, S(0))
        p = add(origin, (r, s*r, f*r, 1-2*e))
        n = (f*(s-1), -f, S(1), S(0))
        require(dot(n, radial) == 0 and along(p, n), 'varying cone')
        c, b = (1-e*e)/(1+e*e), 2*e/(1+e*e)
        radius = exp(F(1, 2))
        # Squared radius is 14 exp(e), fourth coordinate is 4+e from the center.
        q = add(origin, ((c-2*b)*radius, (2*c+b)*radius, 3*radius, 4+e))
        h = sub(q, origin)
        rho = 14*exp(1)
        m = (2*h[0], 2*h[1], 2*h[2], -rho)
        require(dot(h[:3], h[:3]) == rho and along(q, m), 'radial profile')
        d = sub(p, q)
        factor = 2*dot(m, d)/dot(m, m)
        if not (dot(m, d).a[0] and dot(n, d).a[0] and (1+2*factor).a[0]):
            continue
        before, after = turn(m, d), turn(n, d)
        pp = add(q, mul(1/(1+2*factor), before))
        qp = add(origin, turn(n, h))
        hp = sub(qp, origin)
        mp = (2*hp[0], 2*hp[1], 2*hp[2], -rho)
        require(dot(hp[:3], hp[:3]) == rho and mp == turn(n, m), 'new A jet')
        require(sub(pp, origin)[:3] == mul(r/(1+2*factor), radial)[:3], 'new M flat')
        require(along(qp, mp) and along(pp, n), 'horizontal motion of the two jets')
        between = turn(n, before)
        require(sub(pp, qp) == mul(1/(1+2*factor), between), 'new chord incidence')
        require(turn(mp, between) == after, 'same final direction')
        require(sub(p, qp) == after, 'same outgoing ray')
        original = dot(sub(before, d), q)+dot(sub(d, after), p)
        swapped = dot(sub(before, between), pp)+dot(sub(between, after), qp)
        require(original == swapped, 'same scaled optical action')
        changed_action += int(original != 0)
        # The projectivity on the M flat has the expected inverse.
        back = sub(pp, q)
        rev = 2*dot(m, back)/dot(m, m)
        require(add(q, mul(1/(1+2*rev), turn(m, back))) == p, 'inverse marked choice')
        # If the third radius is weighted twice, the tangent isometry generally
        # fails to preserve the new mirror, even as a set.
        failed_wrong_model += int(h[2]*h[2] != hp[2]*hp[2])
        tested += 1
    require(tested >= 40 and failed_wrong_model >= 35 and changed_action >= 35,
            'nonsingular sign and anisotropy controls')
    print('PASS', tested, 'moving cone interchanges through order five, inverse and action,',
          failed_wrong_model, 'anisotropy controls')


if __name__ == '__main__':
    run()
