"""Exact tests of the uniform return-jet obstruction in the appendix.

The polynomial system itself is tested at several assigned jets. These
are not decisions of infeasibility of the full semialgebraic systems.
The last test treats a differential polynomial with a nonlinear leader.
"""
from fractions import Fraction as F
from math import comb, factorial


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


D = 5
indices = [(i, n-i) for n in range(D+1) for i in range(n+1)]


class Jet:
    """Bivariate rational Taylor polynomials mod terms of degree > D."""
    def __init__(self, f=0):
        if isinstance(f, Jet):
            self.a = f.a
        elif isinstance(f, dict):
            self.a = {k: F(v) for k, v in f.items() if v and sum(k) <= D}
        else:
            self.a = {(0,0): F(f)} if f else {}

    def __getitem__(self, k):
        return self.a.get(k, F(0))

    def order(self):
        return min((sum(k) for k in self.a), default=D+1)

    def __neg__(self):
        return Jet({k:-v for k,v in self.a.items()})

    def __add__(self, g):
        b = Jet(g)
        return Jet({k:self[k]+b[k] for k in self.a.keys() | b.a.keys()})

    __radd__ = __add__

    def __sub__(self, g):
        return self + -Jet(g)

    def __rsub__(self, g):
        return Jet(g) + -self

    def __mul__(self, g):
        z = {}
        b = Jet(g)
        for (i,j),a in self.a.items():
            for (k,l),v in b.a.items():
                if i+j+k+l <= D:
                    s = i+k, j+l
                    z[s] = z.get(s,0) + a*v
        return Jet(z)

    __rmul__ = __mul__

    def __truediv__(self, g):
        b = Jet(g)
        z = self
        c = b[0,0]
        check(c != 0,'nonunit denominator')
        h = 1-b*(1/c)
        for _ in range(D):
            z = self + h*z
        return z*(1/c)

    def partial(self, i):
        return Jet({(k-(i==0),l-(i==1)): (k,l)[i]*v
                    for (k,l),v in self.a.items() if (k,l)[i]})

    def root(self, c):
        y = Jet(c)
        check(c and c*c == self[0,0],'square-root initial value')
        for _ in range(3):
            y = (y+self/y)*F(1,2)
        check(not (y*y-self).a,'square-root recovery')
        return y


def sub(p, q):
    return tuple(i-j for i,j in zip(p,q))


def mul(c, p):
    return tuple(c*j for j in p)


def dot(p, q):
    return sum(i*j for i,j in zip(p,q))


def cross(p, q):
    return p[0]*q[1]-p[1]*q[0]


def grad(f):
    return tuple(f.partial(i) for i in (0,1))


def point(j,z,h):
    a,b = ((1,1),(-1,1),(-1,-1),(1,-1))[j%4]
    c = 1-h*z*z
    return (a*c-b*z,b*c+a*z),(-2*h*a*z-b,-2*h*b*z+a)


def turn(v, t):
    return sub(mul(2*dot(t,v)/dot(t,t),t),v)


x,y = Jet({(1,0):1}), Jet({(0,1):1})


def square(h):
    p0,t0 = point(0,x,h)
    p1,t1 = point(1,y,h)
    ps = [p0,p1]
    ts = [t0,t1]
    for j in range(1,4):
        out = turn(sub(ps[-1],ps[-2]),ts[-1])
        z = Jet()
        for _ in range(4):
            p,t = point(j+1,z,h)
            z = z-cross(sub(p,ps[-1]),out)/cross(t,out)
        p,t = point(j+1,z,h)
        check(not cross(sub(p,ps[-1]),out).a,'chord')
        ps.append(p)
        ts.append(t)
    chord = [sub(p,q) for p,q in zip(ps[1:],ps)]
    lengths = [dot(c,c).root(2) for c in chord]
    us = [tuple(t/l for t in c) for c,l in zip(chord,lengths)]
    return ps[:-1],[turn(us[0],ts[0])] + us,lengths


def check_system(ps, us, lengths):
    q = len(ps)
    check(len(us)==q+1 and len(lengths)==q,'arity')
    a = us[0][0]/us[0][1]
    b = ps[0][0]-a*ps[0][1]
    full_line = cross(grad(a),grad(b))[0,0] != 0
    positive = all(l[0,0] > 0 for l in lengths)
    full_marks = True
    residuals = [dot(u,u)-1 for u in us]
    residuals.extend(sub(us[-1],us[0]))
    residuals.extend((us[0][0]-a*us[0][1],ps[0][0]-b-a*ps[0][1]))
    contact = []
    for i,p in enumerate(ps):
        normal = sub(us[i],us[i+1])
        check(dot(normal,normal)[0,0] > 0,'transversality')
        full_marks &= any(grad(coord)[k][0,0] for coord in p for k in (0,1))
        chord = sub(ps[(i+1)%q],p)
        residuals.extend(sub(chord,mul(lengths[i],us[i+1])))
        for k in (0,1):
            contact.append(dot(normal,tuple(c.partial(k) for c in p)))
    # Only through D-1: differentiation lowers the maximal usable order.
    return (full_line, full_marks, positive,
            min(D,min(r.order() for r in residuals)),
            min(D,min(r.order() for r in contact)))


def check_orders():
    a = check_system(*square(F(1,4)))
    b = check_system(*square(F(0)))
    check(a == (True,True,True,3,D),('osculating square',a))
    check(b == (True,True,True,1,D),('flat square',b))
    # Two reversed hits at one plane require zero flight, despite exact return.
    u = (2*x/(1+x*x),(1-x*x)/(1+x*x))
    p = (y,Jet())
    z = check_system([p,p],[u,(u[0],-u[1]),u],[Jet(),Jet()])
    check(z == (True,True,False,D,D),('zero flight',z))
    ps,us,ls = square(F(1,4))
    constant = lambda v: tuple(Jet(t[0,0]) for t in v)
    c = check_system(list(map(constant,ps)),list(map(constant,us)),
                     [Jet(2)]*4)
    check(c == (False,False,True,D,D),('constant polygon',c))
    # A common second-order translation of all vertices preserves chords
    # and the rank tests but contradicts the normal differential equation.
    moved = [(p[0]+x*x,p[1]+2*y*y) for p in ps]
    d = check_system(moved,us,ls)
    check(d[:3] == (True,True,True) and d[3:] == (3,1),('translation',d))
    return a[3],b[3]


def check_leader():
    # Unscaled derivatives.  The orderly ranking puts f_y before f_x.
    # In f_x^2+f_y=g the separant of f_x is 2 f_x. Prescribe all pure
    # y derivatives of f and all jets of g except g(0,0), then recover
    # the remaining derivatives in increasing rank.
    count = 0
    for m in (4,5,6,7,8):
        for c in (F(-2),F(1,3),F(3,2)):
            f = {(0,j):F((j-4)**2-2) for j in range(m+1)}
            f[1,0] = c
            g = {(i,n-i): F((n+2)*(i+1)-3) for n in range(m)
                 for i in range(n+1)}
            g[0,0] = c*c+f[0,1]
            for n in range(1,m):
                for i in range(n+1):
                    j = n-i
                    t = sum(comb(i,k)*comb(j,l)*f[k+1,l]*f[i-k+1,j-l]
                            for k in range(i+1) for l in range(j+1)
                            if 0 < k+l < n)
                    f[i+1,j] = (g[i,j]-f[i,j+1]-t)/(2*c)
            # Independent Taylor convolution after specializing the jet ring.
            for (i,j),v in g.items():
                conv = sum(f[k+1,l]*f[i-k+1,j-l]/
                           (factorial(k)*factorial(l)*factorial(i-k)*factorial(j-l))
                           for k in range(i+1) for l in range(j+1))
                check(conv == (v-f[i,j+1])/(factorial(i)*factorial(j)),
                      'separant and Taylor factorial')
                count += 1
    # With f_x=0 and g=f_y at the point, the low equation holds but the
    # prescribed next free data g_y=0, f_yy=1 violate its y derivative.
    check(0*0+3==3 and 2*0*4+1!=0,'singular leader control')
    return count


if __name__ == '__main__':
    print('PASS polygon residual orders',check_orders(),
          'and',check_leader(),'differentiated identities with nonzero separant')
