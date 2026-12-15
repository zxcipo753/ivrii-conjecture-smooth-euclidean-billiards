"""Finite exact checks for incidence differentiation and Taylor shifts.

A sparse polynomial calculator verifies the identities for several numbers
of slope coordinates. This is not a test for existence of closed orbits.
"""


class Poly(dict):
    """Integer polynomials. A sorted tuple of variable names is a monomial."""

    def __init__(self, a=0):
        if isinstance(a, int):
            super().__init__({(): a} if a else {})
        elif isinstance(a, str):
            super().__init__({(a,): 1})
        else:
            super().__init__((k, v) for k, v in a.items() if v)

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __add__(self, a):
        d = dict(self)
        for m, v in Poly(a).items():
            d[m] = d.get(m, 0) + v
        return Poly(d)

    __radd__ = __add__

    def __sub__(self, a):
        return self + (-Poly(a))

    def __rsub__(self, a):
        return Poly(a) - self

    def __mul__(self, a):
        d, b = {}, Poly(a)
        for m, v in self.items():
            for n, u in b.items():
                p = tuple(sorted(m+n))
                d[p] = d.get(p, 0) + v*u
        return Poly(d)

    __rmul__ = __mul__

    def derivative(self, x):
        d = {}
        for key, val in self.items():
            if x in key:
                k = list(key)
                k.remove(x)
                d[tuple(k)] = val*key.count(x)
        return Poly(d)


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def test(n):
    def vec(prefix):
        return [Poly(prefix+str(i)) for i in range(n)]

    a, b, c, g = (vec(s) for s in 'abcg')
    z, w = Poly('z'), Poly('w')
    X = [b[j]+a[j]*z for j in range(n)]

    # Derivatives of y=f(b+ay) are g_j / denom. Check the inverses.
    s = sum(x*h for x, h in zip(a, g))
    denom = 1-s
    require(denom+s == Poly(1), 'rank one denominator')
    for j in range(n):
        require(g[j]*denom+g[j]*s == g[j], 'chain rule')
        # The two matrices I+a*g^t/denom and I-a*g^t are inverses.
        for k in range(n):
            rowcol = sum((int(i == k)*denom+a[i]*g[k]) *
                         (int(i == j)-a[j]*g[i]) for i in range(n))
            require(rowcol == int(j == k)*denom, 'coordinate inverse')

    def ratio_parts(xx, zz):
        return (1+zz*sum(xx)+sum(u*u for u in xx),
                2+zz*zz+sum((j+1)*v for j, v in enumerate(xx)))

    A, B = ratio_parts(X, z)
    for j in range(n):
        def D(P):
            return P.derivative('a'+str(j))-z*P.derivative('b'+str(j))
        require(not (D(A)*B-A*D(B)), 'first integral derivative')
        require(bool(D(A+a[j])*B-(A+a[j])*D(B)), 'negative control')

    U = [b[j]+c[j]*w+a[j]*(z+w) for j in range(n)]
    V = [b[j]-z*c[j]+(a[j]+c[j])*(z+w) for j in range(n)]
    require(ratio_parts(U, z+w) == ratio_parts(V, z+w), 'Taylor identity')
    Vbad = [b[j]+(a[j]+c[j])*(z+w) for j in range(n)]
    require(ratio_parts(U, z+w) != ratio_parts(Vbad, z+w), 'bad Taylor shift')


if __name__ == '__main__':
    for dim in (1, 2, 3, 5, 8):
        test(dim)
    print('PASS: incidence derivatives, Taylor shift, and corrupted controls in 5 dimensions.')
