"""Finite checks of the grazing substitutions of Parts 1, 3 and 15.

The rank checks use rational Taylor data reduced modulo 1009. Full column
rank after reduction implies full column rank over the rationals. No claim
of injectivity in unbounded degree is made by these tests.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

PRIME = 1009


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def multiply(a, b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) % PRIME
            for i in range(len(a))]


def powers(a, n):
    table = [[1]+[0]*(len(a)-1)]
    for _ in range(n):
        table.append(multiply(table[-1], a))
    return table


def second_root(q, n):
    # Coordinates are X=(c_1,...,c_{m-1},1-sum(c)-w)*s, Z=1+s.
    # The graph is Z=exp(sum X)+sum_j j*X_j^2 (last index omitted).
    # Solving the divided equation for s gives
    #    w=s*q + sum_{i>=1} s^i (1-w)^(i+1)/(i+1)! .
    inv = pow((1+2*q) % PRIME, -1, PRIME)*2 % PRIME
    coeff = [[(-1)**j*comb(i+1,j)*pow(factorial(i+1),-1,PRIME)
              % PRIME for j in range(i+2)] for i in range(n+1)]
    p = [[0]*(n+1) for _ in range(n+1)]
    p[0][0] = 1
    for k in range(1, n+1):
        for i in range(2, k+1):
            p[i][k] = sum(p[i-1][k-j]*p[1][j]
                          for j in range(1, k-i+2)) % PRIME
        rem = sum(coeff[i][j]*p[i][k-j] for i in range(1,k+1)
                  for j in range(min(k-i,i+1)+1))
        p[1][k] = (int(k == 1)-rem)*inv % PRIME
    s = p[1]
    require(s[0] == 0 and s[1] == inv, 'simple near root')
    # Independent check by differentiating the exponential.
    a = [0]+[(s[j]-s[j-1]) % PRIME for j in range(1,n+1)]
    exp = [1]
    for i in range(1,n+1):
        exp.append(sum(j*a[j]*exp[i-j] for j in range(1,i+1))*
                   pow(i,-1,PRIME) % PRIME)
    require(all((exp[i]+q*p[2][i]-s[i]) % PRIME == 0
                for i in range(1,n+1)), 'graph equation')
    return s, exp


def jet_basis(c, degree, n, algebraic=False):
    q = sum(j*v*v for j,v in enumerate(c,1))
    if not algebraic:
        s, exp = second_root(q,n)
    else:
        # One-dimensional algebraic control Z=1+X+X^2/2.
        require(not c, 'control dimension')
        s = [0]+[2*j for j in range(1,n+1)]
        exp = [1]+s[1:]
    x = [[(v*z) % PRIME for z in s] for v in c]
    x.append([((1-sum(c))*z-(s[i-1] if i else 0)) % PRIME
              for i,z in enumerate(s)])
    table = [powers(z,degree) for z in x+[exp]]
    cols = []
    def add(index, left, value):
        if index == len(table):
            cols.append(value)
            return
        for j in range(left+1):
            add(index+1,left-j,multiply(table[index][j],value) if j else value)
    add(0,degree,table[0][0])
    return list(zip(*cols))


def rank(rows):
    pivots = {}
    for row in rows:
        v = list(row)
        while any(v):
            j = next(k for k,x in enumerate(v) if x)
            if j not in pivots:
                inv = pow(v[j],-1,PRIME)
                pivots[j] = [(x*inv) % PRIME for x in v]
                break
            v = [(a-v[j]*b) % PRIME for a,b in zip(v,pivots[j])]
    return len(pivots)


def full_rank():
    cases = []
    for m,d,n in [(1,6,30),(2,5,24),(3,4,18),(4,3,13)]:
        expected = comb(d+m+1,d)
        rows = []
        for c in product(range(d+1),repeat=m-1):
            rows.extend(jet_basis(c,d,n))
        r = rank(rows)
        require(r == expected, ('nearby root independence',m,d,r,expected))
        if m>1:
            r0 = rank(jet_basis((1,)*(m-1),d,expected+3))
            require(r0 < expected,'fixed direction misses relations')
        else:
            r0 = rank(jet_basis((),d,expected+3,True))
            require(r0 < expected,'algebraic mirror control')
        cases.append((m,d,r,r0))
    return cases


def correlated_sheets():
    # Dual tangent (p,b)=(t^2,E), E'=E, in the Euclidean plane.
    # The grazing sheet of sqrt(p) correlates with the individual jet.
    tests = 0
    for t, val in product(map(Q,[-5,-2,2,3,5]), map(Q,[1,7,-3])):
        x = -val/(2*t)
        y = val*(1-t/2)
        dx = -val*(t-1)/(2*t*t)
        dy = val*(1-t)/2
        require(y-t*t*x == val and dy == t*t*dx, 'envelope and slope')
        require(dx and -val/(2*x) == t, 'generic recovery of tangent sheet')
        for sign in (1,-1):
            # Unique lift of the chosen residue root in Q[[w]].
            z = [t*sign]
            for i in range(1,21):
                z.append((int(i == 1)-sum(z[j]*z[i-j] for j in range(1,i)))
                         /(2*z[0]))
            for i in range(len(z)):
                require(sum(z[j]*z[i-j] for j in range(i+1))
                        == (t*t if i == 0 else int(i == 1)), 'Puiseux lift')
            require(z[1] and z[2], 'residue constant cannot be used off grazing')
            for w in map(Q,[-5,0,4,8]):
                jac = 2*t*(-x)-(val-w*dx)
                require(jac == w*dx and bool(jac) == bool(w),
                        'Jacobian has one simple zero')
            tests += 1
    return tests


if __name__ == '__main__':
    print('PASS (graph dimension, degree, rank, control rank)',full_rank(),
          'and',correlated_sheets(),'correlated-sheet lifts')
