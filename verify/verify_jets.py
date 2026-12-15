"""Exact local optics controls, using rational arithmetic only.

The square mirrors are P_i(s)=(1-s^2/4) e_i+s J e_i, where
e_0=(1,1) and e_(i+1)=J e_i. Initial coordinates are the parameters
on the first two mirrors. Each test uses truncated polynomial arithmetic.
The tests concern local Taylor coefficients only.
"""
from fractions import Fraction as F


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


class Series:
    """One-variable Taylor coefficients up to and including degree N."""
    N = 5

    def __init__(self, c=0):
        if isinstance(c, (tuple, list)):
            self.a = (tuple(map(F, c)) + (F(0),) * (self.N+1))[:self.N+1]
        elif isinstance(c, Series):
            self.a = c.a
        else:
            self.a = (F(c),) + (F(0),) * self.N

    def __neg__(self):
        return Series([-u for u in self.a])

    def __sub__(self, v):
        return self + (-Series(v))

    def __rsub__(self, v):
        return Series(v) - self

    def __add__(self, v):
        return Series([a + b for a, b in zip(self.a, Series(v).a)])

    __radd__ = __add__

    def __mul__(self, v):
        b = Series(v).a
        return Series([sum(self.a[j] * b[k-j] for j in range(k+1))
                       for k in range(self.N+1)])

    __rmul__ = __mul__


def point(i, s, c):
    x, y = ((1, 1), (-1, 1), (-1, -1), (1, -1))[i % 4]
    a = 1 - c*s*s
    return (x*a-y*s, y*a+x*s), (-y-2*c*x*s, x-2*c*y*s)


def diff(u, v):
    return u[0]-v[0], u[1]-v[1]


def dot(u, v):
    return u[0]*v[0]+u[1]*v[1]


def cross(u, v):
    return u[0]*v[1]-u[1]*v[0]


def step(i, a, b, c):
    prev = point(i-1, a, c)[0]
    p, tangent = point(i, b, c)
    incoming = diff(p, prev)
    proj = 2*dot(incoming, tangent)
    norm = dot(tangent, tangent)
    reflected = tuple(proj*x-norm*y for x, y in zip(tangent, incoming))

    def residual(s):
        return cross(diff(point(i+1, s, c)[0], p), reflected)

    z = Series()
    require(residual(z).a[0] == 0, "square is not a base orbit")
    require(dot(diff(point(i+1, z, c)[0], p), reflected).a[0] > 0,
            "wrong travel sign")
    slope = residual(Series([0, 1])).a[1] - residual(z).a[1]
    require(slope != 0, "next intersection not transverse")
    for k in range(1, Series.N+1):
        z = z + Series([0]*k + [-residual(z).a[k]/slope])
    require(not any(residual(z).a), "implicit solution fails")
    return z


def iterate(u, v, c=F(1, 4)):
    a, b = x, y = Series([0, u]), Series([0, v])
    for i in range(1, 5):
        a, b = b, step(i, a, b, c)
    return (a-x).a, (b-y).a


def main():
    # Cubic identities are checked on four distinct slopes. Extra slopes,
    # including the vertical direction, test substitutions and signs.
    for u, v in [(1, k) for k in range(6)] + [(0, 1), (2, -3), (3, 1)]:
        da, db = iterate(u, v)
        require(not any(da[:3] + db[:3]), "lower-order identity lost")
        require((da[3], db[3]) == (v*(v*v-u*u), u*(v*v-u*u)),
                "incorrect cubic")
    control = iterate(1, 0, c=F(0))
    require((control[0][1], control[1][1]) == (-4, 4),
            "flat control did not detect the linear discrepancy")
    print("PASS: square return agrees through order 2, explicit nonzero cubic, flat control.")


if __name__ == "__main__":
    main()
