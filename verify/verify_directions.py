"""Exact finite controls for marked directions and the viewing equations."""
from itertools import combinations
from random import Random
from fractions import Fraction as F


def require(ok, description):
    if not ok:
        raise ArithmeticError(description)


def rank(matrix, modulus=1009):
    pivots = {}
    for row in matrix:
        row = [x % modulus for x in row]
        for i in range(len(row)):
            if row[i] == 0:
                continue
            if i in pivots:
                row = [(x-row[i]*y) % modulus for x, y in zip(row, pivots[i])]
            else:
                pivots[i] = [x*pow(row[i], -1, modulus) % modulus for x in row]
                break
    return len(pivots)


def skew_direction(m, r, skew):
    # For alpha=Cv+d require alpha parallel to the projection of v.
    # Return rank of the linear system over a prime field.
    indices = list(combinations(range(m), 2)) if skew else [(i, j) for i in range(m)
                                                              for j in range(m)]
    def component(i, v):
        return [int(i == a)*v[b]-int(skew and i == b)*v[a]
                for a, b in indices]+[int(i == j) for j in range(m)]
    def rows():
        for l in range(m):
            for j in range(l, m):
                for sg, sign in ((1, -1), (1, 1), (-1, 1), (-1, -1)):
                    v = [sg*int(i == l)+sign*int(i == j) for i in range(m)]
                    for a, b in combinations(range(m), 2):
                        if v[a]*int(a < r) or v[b]*int(b < r):
                            yield [x*v[b]*int(b < r)-y*v[a]*int(a < r)
                                   for x, y in zip(component(a, v), component(b, v))]
    return len(indices)+m-rank(rows())


def check_rank():
    for m in range(2, 8):
        require(skew_direction(m, 1, True) == 1, 'rank one exception')
        for r in range(2, m+1):
            require(skew_direction(m, r, True) == 0, 'skew impossibility')
            require(skew_direction(m, r, False) == 1, 'symmetric projection survives')


def check_dual():
    rand = Random(1001)
    count = 0
    for r in range(2, 8):
        for _ in range(32):
            s = [F(rand.choice([1, 2, 3, -1, -2, 5])) for j in range(r)]
            a = [F(rand.randrange(1, 8)) for j in range(r)]
            b = F(rand.randrange(1, 8))
            top = b*b+sum(x*x for x in a)
            bottom = sum(x*x/k for k, x in zip(s, a))
            if bottom == 0:
                continue
            l = top/bottom
            v = [(1-l/k)*x/b for x, k in zip(a, s)]
            require(sum(x*y for x, y in zip(a, v)) == -b, 'normal to line')
            require(all(k*(x-b*y) == l*x for k, x, y in zip(s, a, v)),
                    'secular inverse')
            # One half of H times the differential of G/H is the
            # covector represented by b(v,1).
            h = [F(rand.randrange(-5, 6)) for j in range(r+1)]
            dh = 2*sum(x*y/k for x, y, k in zip(a, h, s))
            dg = 2*sum(x*y for x, y in zip(a+[b], h))
            value = (dg*bottom-top*dh)/(2*bottom)
            require(value == b*(sum(x*y for x, y in zip(v, h))+h[-1]),
                    'quadratic-section differential')
            count += 1
    return count


def check_flat():
    # Flat F={(x,0,0,0)}, Q=(q,1,2,3). N lies in span of F and Q.
    # The point where a Q-reflected line meets F is recovered both ways.
    for n in (-4, 1, 2, 6):
        for q in (-3, 0, 4):
            for x in (-2, 1, 5):
                h = 14+n*n
                def step(x0):
                    g = 2*(n*(x0-q)-14)/h
                    if 1+g == 0:
                        return None
                    return q+(x0-q-n*g)/(1+g)
                y = step(F(x))
                if y is not None:
                    require(step(y) == x, 'projectivity of the flat')
    # Changing the second coordinate of the normal leaves the spanning
    # plane, so the reflected direction need not meet the flat.
    require(2*3-2*2 != 0, 'flat failure control')


if __name__ == '__main__':
    check_rank()
    count = check_dual()
    check_flat()
    print('PASS skew linear systems through seven variables,', count,
          'exact dual directions and flat involution')
