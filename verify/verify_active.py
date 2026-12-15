"""Exact checks of the spherical and flat frame calculations.

Small Laurent polynomials with integer coefficients. The only negative
powers used are powers of the nonzero geodesic curvature k.
"""
from fractions import Fraction as Fr


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


class P:
    names = "k w h K z y c s a b d e A B".split()
    one = tuple(0 for name in names)

    def __init__(self, x):
        if isinstance(x, P):
            self.v = x.v
        elif isinstance(x, dict):
            self.v = {k: v for k, v in x.items() if v}
        elif isinstance(x, str):
            self.v = {tuple(int(x == j) for j in self.names): 1}
        else:
            self.v = {self.one: x} if x else {}

    def __add__(self, other):
        v = self.v.copy()
        for key, num in P(other).v.items():
            v[key] = v.get(key, 0)+num
        return P(v)

    __radd__ = __add__

    def __neg__(self):
        return P({key: -v for key, v in self.v.items()})

    def __sub__(self, other):
        return self+-P(other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        ans = {}
        for e1, a1 in self.v.items():
            for e2, a2 in P(other).v.items():
                key = tuple(x+y0 for x, y0 in zip(e1, e2))
                ans[key] = ans.get(key, 0)+a1*a2
        return P(ans)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            check(len(self.v) == 1, 'negative power of sum')
            return P({tuple(x*n for x in e1): 1 for e1, v in self.v.items() if v == 1})
        p = P(1)
        for _ in range(n):
            p *= self
        return p

    def diff(self, name):
        i = self.names.index(name)
        return P({e1[:i]+(e1[i]-1,)+e1[i+1:]: e1[i]*v
                  for e1, v in self.v.items() if e1[i]})

    def circle(self):
        i = self.names.index("c")
        ans = P(0)
        for key, val in self.v.items():
            ans += P({key[:i]+(key[i] % 2,)+key[i+1:]: val})*(1-s*s)**(key[i]//2)
        return ans

    def zero(self, name):
        check(not self.v, name)


k, w, h, K, z, y, c, s, a, b, d, e, A, B = map(P, P.names)


def operator(dk, dw, dh=0, dz=0):
    return lambda f: (dk*f.diff('k')+dw*f.diff('w')+dh*f.diff('h')+dz*f.diff('z'))


def bracket(t, n, f):
    return t(n(f))-n(t(f))+k*t(f)+w*n(f)


def riccati():
    def along(f):
        return ((c*a+s*b)*f.diff('k')+(c*d+s*e)*f.diff('w')
                +(c*A+s*B)*f.diff('h')+(c*k+s*w)*(s*f.diff('c')-c*f.diff('s')))

    def equation(num, den):
        return den*along(num)-num*along(den)-num**2-K*den**2

    single = equation(k+h*c*s, s)
    one = ((a+k*w-2*k*h)*c*s
           +(b-k*k+h*w-K+(A-h*(h+w))*c*c+(B+h*k)*s*c)*s*s)
    (single-one).circle().zero('single Riccati coefficients')
    pair = equation(k*c-w*s, s*c)
    two = ((a+3*k*w)*c**3*s-(e-3*k*w)*s**3*c
           +(b-d-k*k-w*w-K)*c**2*s**2)
    (pair-two).circle().zero('pair Riccati coefficients')
    check((pair-two+2*K*s*s*c*c).circle().v, 'wrong curvature control')


def single_frame():
    t = operator(k*(2*h-w), -w*(h+w), h*(h+w))
    n = operator(k*k+K-h*w, y, -h*k)
    (bracket(t, n, h)-h*(k*w-y)).zero('single h bracket')
    n = operator(k*k+K-h*w, k*w, -h*k)
    expr = -2*((h-w)*(K-h*w)-3*h*k*k)
    (bracket(t, n, k)-expr).zero('single k bracket')
    (n(expr)-k*expr-16*k*h*(K-h*w)).zero('single derivative')
    t = operator(-k*w, -w*w)
    n = operator(k*k+K, y)
    (bracket(t, n, k)-(2*K*w-k*k*w+k*y)).zero('zero h')
    n = operator(k*k+K, k*w-2*K*w*k**-1)
    (bracket(t, n, w)+6*K*w*w*k**-1).zero('zero h curvature')


def paired_frame():
    # z=t w. The second-order equations follow by commuting the frame.
    t = operator(-3*k*w, z, dz=-2*w*(2*K+2*k**2+2*w**2+3*z))
    n = operator(z+K+k**2+w**2, 3*k*w, dz=2*k*(-3*w**2+2*z))
    for f in [k, w, z]:
        bracket(t, n, f).zero('pair brackets')
    # f=lift, X=k^(-1/3) f. Compare every coefficient in the
    # differentiated normalized lift against p and q in the proof.
    tlog = -w
    (t(k)-3*tlog*k).zero('normalized lift scale')
    p = K+k*k-3*w*w-3*z
    q = 3*w*(2*K+k*k+2*w*w+2*z)
    (3*t(tlog)-3*tlog**2+K+k*k-p).zero('p coefficient')
    (t(t(tlog))-2*tlog**3+tlog*(K+k*k)-3*tlog*K-q).zero('q coefficient')
    (t(p)-2*q).zero('projective conic criterion')
    check((t(p)+2*q).v, 'wrong sign control')


def conic_coefficients():
    # Taylor terms of z = k t^2 + a t z + b z^2.
    e2 = k
    e3 = a*e2
    e4 = a*e3+b*e2**2
    e5 = a*e4+2*b*e2*e3
    (e5*e2**2-3*e3*e4*e2+2*e3**3).zero('conic fifth coefficient')
    # Normalized projective equation has solutions from the symmetric
    # square of a second-order scalar equation with potential p/4.
    for p in range(-8, 8):
        for dp in range(-5, 5):
            u, v, du, dv = map(Fr, [2, -3, 5, 7])
            ddu, ddv = -p*u/4, -p*v/4
            d3u, d3v = -(dp*u+p*du)/4, -(dp*v+p*dv)/4
            check(d3u*v+3*ddu*dv+3*du*ddv+u*d3v+
                  p*(du*v+u*dv)+dp*u*v/2 == 0, 'symmetric product')


if __name__ == '__main__':
    riccati()
    single_frame()
    paired_frame()
    conic_coefficients()
    print('PASS spherical and flat frames, projective normalization and conic identities')
