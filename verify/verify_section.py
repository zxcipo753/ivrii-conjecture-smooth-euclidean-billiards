"""Finite checks on the dimension bound and the signed action of an open path.

An equilateral orbit in the ball is computed over Q(sqrt(3)), including
the derivative through all three impacts. Exterior returns use unit vectors
with rational coordinates. No measure assertion is delegated to these tests.
"""
from fractions import Fraction as Q
from itertools import product


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


class A:
    """Element of Q(sqrt(3))."""
    def __init__(self,a=0,b=0):
        self.a,self.b = (a.a,a.b) if isinstance(a,A) else (Q(a),Q(b))

    def __add__(self,x):
        x=A(x)
        return A(self.a+x.a,self.b+x.b)

    __radd__ = __add__

    def __neg__(self):
        return A(-self.a,-self.b)

    def __sub__(self,x):
        return self+-A(x)

    def __rsub__(self,x):
        return A(x)+-self

    def __mul__(self,x):
        x=A(x)
        return A(self.a*x.a+3*self.b*x.b,self.a*x.b+self.b*x.a)

    __rmul__ = __mul__

    def __eq__(self,x):
        x=A(x)
        return self.a == x.a and self.b == x.b


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def scale(s,x):
    return tuple(s*y for y in x)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def equilateral():
    # In each orthonormal frame set u=-sin(phi)x+cos(phi)t.  Derivative
    # with respect to phi is carried by the actual collision equations.
    s,c=A(0,Q(1,2)),A(Q(1,2))
    checks = 0
    for d in (2,3,4,7,15):
        for e,j in [(0,1),(d-1,0)]:
            for sign in (-1,1):
                x = tuple(A(int(i==e)) for i in range(d))
                t = tuple(A(sign*int(i==j)) for i in range(d))
                u = add(scale(-s,x),scale(c,t))
                dx = (A(),)*d
                du = add(scale(-c,x),scale(-s,t))
                x0,u0=x,u
                action = A()
                for k in range(3):
                    l = -2*dot(x,u)
                    dl = -2*(dot(dx,u)+dot(x,du))
                    check(l == A(0,1) and dl == 1,'travel length and variation')
                    x = add(x,scale(l,u))
                    dx = add(dx,add(scale(dl,u),scale(l,du)))
                    h = 2*dot(u,x)
                    dh = 2*(dot(du,x)+dot(u,dx))
                    action += h*dot(x,x)
                    u = add(u,scale(-h,x))
                    du = add(du,add(scale(-dh,x),scale(-h,dx)))
                    check(dot(x,x)==1 and dot(u,u)==1 and dot(x,u)==-s,
                          'sphere impact')
                    check(dot(x,dx)==0 and dot(u,du)==0, 'variation on unit spheres')
                    check((x==x0)==(k==2),'least period three')
                check(u==u0 and action==A(0,3),'identity on the frame and total action')
                check(dx==scale(6,t),'transverse derivative nonzero')
                checks+=1
    return checks


def excess():
    # Rational unit vectors. Each nontrivial direction change determines
    # a unique specular tangent hyperplane at a given point.
    vectors = [(Q(1-j*j,1+j*j), Q(2*j,1+j*j)) for j in range(-4,5)]
    incoming = (Q(1),Q(0))
    tests=0
    for a,b in product(vectors,repeat=2):
        if a[1]*b[1]>=0:
            continue
        la,lb=abs(b[1]),abs(a[1])
        first=(Q(1),Q(-2))
        middle=add(first,scale(la,a))
        last=add(middle,scale(lb,b))
        check(last[1]==first[1], 'line return')
        action=0
        for p,u,v in [(first,incoming,a),(middle,a,b),(last,b,incoming)]:
            n=add(u,scale(-1,v))
            check(dot(n,n)>0 and dot(n,n)==2*dot(n,u),'transverse specular change')
            action+=dot(n,p)
        gap=la+lb-dot(incoming,add(last,scale(-1,first)))
        check(gap==action and gap==la*(1-a[0])+lb*(1-b[0]) and gap>0,
              'positive length excess')
        tests+=1
    check(tests==32,'test size')
    check(1-dot(incoming,incoming)==0,'unreflected control')
    return tests


if __name__ == '__main__':
    print('PASS',equilateral(),'ball sections and their transverse derivatives,',
          excess(),'signed length comparisons')
