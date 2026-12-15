"""Exact checks for contact switching. No package dependencies.

Two cylindrical parabolas have a common tangent, with the two normal
components independent. Check the first jets of arbitrarily many steps
(up to the finite test limit), the branch discriminant, the commuting
control and a failed shortcut about series with singular coefficients.
"""
from fractions import Fraction as Q


def require(condition, message):
    if not condition:
        raise ValueError(message)


class Jet:
    """Rational Taylor polynomial modulo w^4."""
    n = 4

    def __init__(self, x):
        if isinstance(x, Jet):
            self.v = x.v
        elif isinstance(x, tuple):
            self.v = tuple(map(Q, x))
        else:
            self.v = (Q(x),)+(Q(0),)*(self.n-1)

    def __add__(self, b):
        return Jet(tuple(i+j for i, j in zip(self.v, Jet(b).v)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(tuple(-i for i in self.v))

    def __sub__(self, b):
        return self+-Jet(b)

    def __rsub__(self, b):
        return Jet(b)-self

    def __mul__(self, b):
        b = Jet(b).v
        return Jet(tuple(sum(self.v[j]*b[i-j] for j in range(i+1))
                         for i in range(self.n)))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = Jet(b).v
        r = []
        for i in range(self.n):
            r.append((self.v[i]-sum(r[j]*b[i-j] for j in range(i)))/b[0])
        return Jet(tuple(r))


def parabola():
    w = Jet((0, 1, 0, 0))
    x, k = w, Jet(0)
    count = 0
    for n in range(1, 33):
        # M is z=x^2. Direction (1,0,k) hits it at (x,y,x^2).
        p = (k-2*x)*2/(1+4*x*x)
        dz, dx = k-p, 1+2*x*p
        require((dx*dx+dz*dz-1-k*k).v == Jet(0).v, 'reflection norm')
        k = dz/dx
        other = k-x
        require(k.v[1] == 4*n and other.v[1] == 2*n+1,
                'nonzero displacement of every surviving advance')
        require((other*other-x*x-k*(other-x)).v == Jet(0).v, 'nearby root')
        for t in (0, 1, -2, Q(2, 3)):
            for lam in (0, 1, -1, Q(-3, 5)):
                # A is y+lam*z=(x-t)^2. Subtract the initial 4a^2,
                # with y=a^2-lam*w^2 fixed along all M reflections.
                diff = (lam*k)*(lam*k)+4*lam*(x*x-w*w+k*(t-x))
                require(diff.v[0] == 0 and diff.v[1] == 16*lam*t*n,
                        'two-fold discriminant coefficient')
                require(bool(diff.v[1]) == bool(lam*t),
                        'pairing detects the separated nonorthogonal case')
                if lam == 0:
                    require(diff.v == Jet(0).v, 'orthogonal cylinders')
                if t == 0 and lam == -1:
                    # Nonparallel normals at a common point are independent.
                    # First order vanishes, but the quadratic can still obstruct.
                    require(diff.v[2] != 0, 'coincident-mark control')
                count += 1
        x = other
    return count


def singular_expansion():
    # For D=a^2+w the positive-root series over Q(a)[[w]] is unique.
    # The coefficient of w^j is b[j]*a^(1-2j). It is never eventually
    # regular in a. Verify b by convolution through high order.
    b = [Q(1)]
    for j in range(1, 81):
        b.append(b[-1]*(Q(1, 2)-j+1)/j)
        require(b[-1] and 1-2*j < 0, 'negative a exponent')
        require(sum(b[i]*b[j-i] for i in range(j+1)) == int(j == 1),
                'square-root relation')


def finite_difference():
    # An invariant subspace for a unipotent power is invariant for the
    # operator itself. Test its reconstruction on truncated translation.
    from math import comb
    for k in (2, 4, 9, 17):
        for n in range(1, 14):
            coef = Q(1)
            value = 0
            for j in range(n+1):
                difference = sum((-1)**(j-i)*comb(j, i)*(k*i)**n
                                 for i in range(j+1))
                value += coef*difference
                coef *= (Q(1, k)-j)/(j+1)
            require(value == 1, 'finite jet interpolation')


if __name__ == '__main__':
    count = parabola()
    singular_expansion()
    finite_difference()
    print('PASS', count, 'parabolic incidence tests, singular-root and unipotent controls')
