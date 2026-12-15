"""Exact polynomial tests for planar ray fields and the spiral obstruction.

Uses only integer and rational arithmetic. Checks the displayed identities
and leading pole coefficients, not the differential-field reductions.
"""
from fractions import Fraction as F
from itertools import product


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


class Poly:
    """Sparse polynomials over Z with a fixed set of variables."""

    names = 'k w h c s kt kn wt wn ht hn a y'.split()
    zero = (0,)*len(names)

    def __init__(self, x):
        if isinstance(x, Poly):
            self.p = x.p
        elif isinstance(x, dict):
            self.p = {p: a for p, a in x.items() if a}
        elif isinstance(x, str):
            v = list(self.zero)
            v[self.names.index(x)] = 1
            self.p = {tuple(v): 1}
        else:
            self.p = {self.zero: x} if x else {}

    def __add__(self, b):
        v = dict(self.p)
        for e, z in Poly(b).p.items():
            v[e] = v.get(e, 0)+z
        return Poly(v)

    __radd__ = __add__

    def __neg__(self):
        return Poly({e: -z for e, z in self.p.items()})

    def __sub__(self, b):
        return self+(-Poly(b))

    def __rsub__(self, b):
        return Poly(b)-self

    def __mul__(self, b):
        v = {}
        for i, a in self.p.items():
            for j, b0 in Poly(b).p.items():
                e = tuple(m+n for m, n in zip(i, j))
                v[e] = v.get(e, 0)+a*b0
        return Poly(v)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(n >= 0, 'negative exponent')
        v = Poly(1)
        for _ in range(n):
            v *= self
        return v

    def d(self, letter):
        i = self.names.index(letter)
        v = {}
        for e, z in self.p.items():
            if e[i]:
                v[e[:i]+(e[i]-1,)+e[i+1:]] = z*e[i]
        return Poly(v)

    def sub(self, letter, value):
        i = self.names.index(letter)
        v = Poly(0)
        for e, z in self.p.items():
            v += Poly({e[:i]+(0,)+e[i+1:]: z})*Poly(value)**e[i]
        return v

    def on_circle(self):
        i = self.names.index('c')
        v = Poly(0)
        for e, z in self.p.items():
            v += Poly({e[:i]+(e[i] % 2,)+e[i+1:]: z})*(1-s*s)**(e[i]//2)
        return v

    def vanishes(self):
        return not self.p


k, w, h, c, s, kt, kn, wt, wn, ht, hn, a, y = map(Poly, Poly.names)


def directional(p):
    return ((k*c+w*s)*(s*p.d('c')-c*p.d('s'))+
            (kt*c+kn*s)*p.d('k')+(wt*c+wn*s)*p.d('w')+
            (ht*c+hn*s)*p.d('h'))


def riccati(num, den):
    return den*directional(num)-num*directional(den)-num**2


def check_riccati():
    one = riccati(k+h*c*s, s)
    rhs = ((kt+k*w-2*k*h)*c*s+s*s*(kn-k*k+(ht-h*h)*c*c+
                                        (hn+h*k)*s*c+h*w*s*s))
    require((one-rhs).on_circle().vanishes(), 'one tangent')
    two = riccati(k*c-w*s, s*c)
    rhs = ((kt+3*k*w)*c**3*s-(wn-3*k*w)*s**3*c+
           (kn-wt-k*k-w*w)*s*s*c*c)
    require((two-rhs).on_circle().vanishes(), 'two tangents')
    require(not (two-rhs+2*k*w*c*s).on_circle().vanishes(), 'bad sign control')


def tangent(p):
    return (p.d('k')*k*(2*h-w)-p.d('w')*w*(h+w)+p.d('h')*h*(h+w))


def normal(p):
    return (p.d('k')*(k*k-h*w)+p.d('w')*wn-p.d('h')*h*k)


def comm(p):
    # Used only on k and h, so no derivative of the placeholder wn is needed.
    return tangent(normal(p))-normal(tangent(p))+k*tangent(p)+w*normal(p)


def check_frame():
    require((comm(h)-h*(k*w-wn)).vanishes(), 'commutator h')
    require((comm(k).sub('h', 0)-k*(wn-k*w)).vanishes(), 'commutator k at h=0')
    r = 3*k*k-w*(w-h)
    require((comm(k).sub('wn', k*w)-2*h*r).vanishes(), 'commutator k')
    require((normal(r).sub('wn', k*w)-2*k*(r-4*h*w)).vanishes(), 'normal derivative')
    require((k*tangent(w)-w*tangent(k)).sub('h', 0).vanishes(), 'tangent ratio')
    require((k*normal(w)-w*normal(k)).sub('h', 0).sub('wn', k*w).vanishes(),
            'normal ratio')


def check_spiral():
    # rho = cot(gamma) is the dilation per unit rotation. y=tan(v).
    n1, d1 = (a-y)-a*(1+a*y), 1+a*y
    n2, d2 = -(a+y)+a*(1-a*y), 1-a*y
    require((n1+(1+a*a)*y).vanishes() and (n2-n1).vanishes(),
            'two spiral logarithmic derivatives')
    n, d = d2-d1, d2
    require((n.d('y')*d-n*d.d('y')+2*a).vanishes(), 'ratio derivative')
    require(n.sub('a', 0).vanishes(), 'circle control')
    # The linear spiral vector field V(x)=a x+J x supplies the tangent point
    # on every ray. At a normalized hit, the focal distance is sin(v).
    X, Y = a+(1+a*a)*s*c, -1+(1+a*a)*s*s
    require(((a*X-Y)*s-(a*Y+X)*c).on_circle().vanishes(), 'spiral web')
    for pitch, t in product([F(1), F(-2), F(1, 3)], [F(1, 5), F(-1, 7)]):
        f = (pitch-t)/(1+pitch*t)-pitch
        g = -(pitch+t)/(1-pitch*t)+pitch
        require(f and g and (f-g)/f == -2*pitch*t/(1-pitch*t),
                'normalized derivative on a ray')


def check_fold():
    # For y=k x^2/2, a=k x+w and b=k x^2/2-a x.
    # In local pencil coordinates, b-b_tangent(a)=w^2/(2k).
    # The outgoing slope is k x-w to first order.
    for curvature, x0, eps in product([-5, 1, 4], range(-2, 3), range(-3, 4)):
        slope = curvature*x0+eps
        b = F(curvature*x0*x0, 2)-slope*x0
        require(b+F(slope*slope, 2*curvature) == F(eps**2, 2*curvature),
                'fold equation')
        x1 = x0+F(2*eps, curvature)
        require(F(curvature, 2)*x1*x1-slope*x1 == b, 'sheet switch')
    # (d/d(w^2))^r of 1/w has leading coefficient (-1)^r (2r-1)!!/2^r.
    c0, num, power = F(1), 1, -1
    for i in range(1, 33):
        c0 *= F(power, 2)
        power -= 2
        num *= 1-2*i
        require(c0 == F(num, 2**i) and power == -2*i-1 and c0,
                'prolongation pole')


def main():
    check_riccati()
    check_frame()
    check_spiral()
    check_fold()
    print('PASS: Riccati identities, frame commutators, spiral and circle tests, fold and derivative orders.')


if __name__ == '__main__':
    main()
