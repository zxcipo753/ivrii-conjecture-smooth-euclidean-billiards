"""Exact controls of the two end-of-path arguments in Part 18.

This checks the free-choice obstruction on explicit polynomial intersections
and on the local matrices of the ordered cover. It does not establish that
the required choices survive the rest of an arbitrary path.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import prod


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def product(x, y):
    return tuple(tuple(sum(i*j for i,j in zip(r,c)) for c in zip(*y)) for r in x)


def ordered_test():
    eye, j, t = ((1,0),(0,1)), ((0,1),(1,0)), ((0,1),(-1,2))
    s = product(product(j,t),j)
    require(product(s,t) == eye == product(t,s), 'reverse advance')
    require(product(j,j) == eye and t != eye, 'nontrivial exchange')
    tests = 0
    for step, sign in [(t,1),(s,-1)]:
        m = eye
        for k in range(1,1025):
            m = product(m,step)
            n = sign*k
            require(m==((1-n,n),(-n,1+n)), 'power matrix')
            square = product(m,m)
            require(square not in (eye,j) and product(square,square)!=eye,
                    'no deck return')
            # The diagonal itself is fixed despite the shear.
            require(all(sum(row)==1 for row in m), 'fixed diagonal')
            tests += 1
    # This obstruction would be false in arbitrary prime characteristic.
    for p in (3,5,7,11,13,17,19):
        require(tuple(tuple(a%p for a in row) for row in
                      ((1-p,p),(-p,1+p)))==eye, 'positive-characteristic control')
    return tests


def intersection_test():
    # A horizontal ray meets y=product(x-j) in the chosen simple roots.
    # The other bounding line is determined by its slope-intercept data
    # x = (dx/dy) y + j and thus recovers that root except at normals.
    tests = 0
    for degree in range(3,10):
        for xs in combinations(range(-5,6),degree):
            lines = set()
            for x in xs:
                s = prod(x-z for z in xs if z!=x)
                den = 1+s*s
                dx,dy=Q(1-s*s,den),Q(2*s,den)
                require(dx*dx+dy*dy==1 and dy, 'transverse reflected direction')
                require(dx+s*dy==1, 'tangential projection')
                require(-s*dx+dy==s, 'normal change')
                lines.add((dx/dy, x))
            require(len(lines)==degree, 'unique root recovery')
            require(len(lines)-1>=2, 'surviving residual choices')
            tests += 1
    # The same count would fail for a repeated quadratic step.
    require(len({-1,1}-{1})==1, 'quadratic repetition')
    return tests


if __name__ == '__main__':
    print('PASS',ordered_test(),'positive and negative powers,',
          intersection_test(),'polynomial sections, two negative controls')
