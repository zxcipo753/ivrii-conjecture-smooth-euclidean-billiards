"""Exact spot tests of the conic norm argument, in good odd characteristics.

The finite-field computations check polynomial identities, degrees over
F_p(t), and the exceptional midpoint mechanism. Nonperiodicity over a
function field in characteristic zero is proved separately in the note.
"""
P = 1009


def require(x, msg):
    if not x:
        raise ArithmeticError(msg)


def trim(t):
    a = [v % P for v in t]
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def plus(a, b):
    c = list(a)+(max(0, len(b)-len(a)))*[0]
    for j, v in enumerate(b):
        c[j] += v
    return trim(c)


def times(a, b):
    p = [0]*(len(a)+len(b))
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            p[i+j] += x*y
    return trim(p)


def divmod_poly(a, b):
    require(b, 'zero polynomial divisor')
    q = [0]*max(0, len(a)-len(b)+1)
    inv = pow(b[-1], P-2, P)
    while a and len(a) >= len(b):
        n = len(a)-len(b)
        c = inv*a[-1] % P
        q[n] = c
        a = plus(a, (0,)*n+tuple(-c*u for u in b))
    return trim(q), a


def exact(a, b):
    q, r = divmod_poly(a, b)
    require(not r, 'inexact polynomial division')
    return q


def gcd(a, b):
    while b:
        a, b = b, divmod_poly(a, b)[1]
    return a


class R:
    """A rational function of t over F_P."""

    def __init__(self, a, b=(1,)):
        if isinstance(a, R):
            self.a, self.b = a.a, a.b
            return
        a = trim((a,) if isinstance(a, int) else a)
        b = trim(b)
        require(b, 'division by zero')
        g = gcd(a, b)
        a, b = exact(a, g), exact(b, g)
        c = pow(b[-1], P-2, P)
        self.a = trim([x*c for x in a])
        self.b = trim([x*c for x in b])

    def __add__(self, w):
        w = R(w)
        return R(plus(times(self.a, w.b), times(w.a, self.b)),
                 times(self.b, w.b))

    __radd__ = __add__

    def __neg__(self):
        return R([-x for x in self.a], self.b)

    def __sub__(self, w):
        return self+(-R(w))

    def __rsub__(self, w):
        return R(w)+(-self)

    def __mul__(self, w):
        w = R(w)
        return R(times(self.a, w.a), times(self.b, w.b))

    __rmul__ = __mul__

    def __truediv__(self, w):
        w = R(w)
        return R(times(self.a, w.b), times(self.b, w.a))

    def __rtruediv__(self, w):
        return R(w)/self

    def __eq__(self, w):
        w = R(w)
        return self.a == w.a and self.b == w.b

    def sq(self):
        return self*self

    def deg(self):
        return max(len(self.a), len(self.b))-1


t = R((0, 1))


def low_pair(e):
    return e in ((1, 0), (0, 1), (1, 1), (2, 2))


def check_ellipse(p, q, aa, bb):
    # x^2/aa+y^2/bb=1. The quadratic is the chord level equation.
    def level(x, y):
        return (x-y).sq()/((1-x*y).sq()/aa+(x+y).sq()/bb)

    lam = level(p, q)
    d = lam.deg()
    require(d > 0, 'vertical test data')
    e = [p.deg(), q.deg()]
    for j in range(4):
        # Sum of the roots, with the current contact q fixed.
        a2 = 1-lam*(q.sq()/aa+R(1)/bb)
        a1 = -2*q-2*lam*q*(R(1)/bb-R(1)/aa)
        r = -a1/a2-p
        require(level(q, r) == lam, 'wrong conic level')
        require(p.deg()+r.deg() == d+2*q.deg(), 'wrong height')
        e.append(r.deg())
        p, q = q, r
    require(not low_pair(tuple(e[2:4])) and not low_pair(tuple(e[4:6])),
            'unexpected second low pair')


def check_parabola(p, q, special):
    k = 2*(1+2*p.sq()+2*q.sq())/(1+4*p*q)
    require(k.deg() > 0, 'vertical parabolic data')
    a = [p, q]
    for j in range(6):
        require(4*(p.sq()+q.sq()-k*p*q) == k-2, 'wrong parabolic level')
        p, q = q, k*q-p
        a.append(q)
    if special:
        require(a[1] == a[2] and a[0] == a[3] and a[5].deg() == 3,
                'exceptional ramification not detected')
    for j in (2, 4, 6):
        require(low_pair((a[j].deg(), a[j+1].deg())) == (special and j == 2),
                'unexpected parabolic pair')


def check_circle(p, q):
    r = q/p
    require(r.deg() > 0, 'vertical circular data')
    e = [p.deg()]
    for j in range(7):
        p = p*r
        e.append(p.deg())
    require(all(e[i-1]+e[i+1] >= 2*e[i] for i in range(1, 7)),
            'circle degree convexity')
    for j in (2, 4, 6):
        require(not low_pair((e[j], e[j+1])), 'circular pair returned')


def check_extremes():
    for pattern in range(1, 256):
        supp = {i for i in range(8) if (pattern >> i) & 1}
        for step in (1, 2, 3):
            odd = {i-step for i in supp} ^ {i+step for i in supp}
            for residue in range(2*step):
                sub = [i for i in supp if i % (2*step) == residue]
                if sub:
                    lo, hi = min(sub)-step, max(sub)+step
                    require({lo, hi} <= odd, 'extreme was cancelled')
                    require((hi-lo) % (2*step) == 0, 'parity mismatch')
                    if hi-lo == 2:
                        require(lo+1 in supp, 'midpoint missing')
    # Finite cyclic orbits are a negative control to the nonperiodicity step.
    cycle = set(range(5))
    require({(x+1) % 5 for x in cycle} == {(x-1) % 5 for x in cycle},
            'finite-orbit cancellation control')


def main():
    require(all(P % i for i in range(2, 32)), 'modulus not prime')
    sqrt_i = next(a for a in range(1, P) if (a*a+1) % P == 0)
    cases = [(t, 3*t+1), (t, (t+2)/(t-3)), (t, R(2)), (R(3), t),
             (t, (2*t+5)/(t+1))]
    for p, q in cases:
        check_ellipse(p, q, 9, 4)
        check_ellipse(p, q, 4, -9)
        check_parabola(p, q, False)
        check_circle(p, q)
    check_parabola(t, R(0), False)
    for sign in (1, -1):
        check_parabola(t, R(sign*sqrt_i)/2, True)
    check_extremes()
    print('PASS: conic degrees, two exceptional rulings, 765 finite-support norm tests, cyclic control.')


if __name__ == '__main__':
    main()
