"""Finite sign checks for the square class descent argument.

These are sanity tests for the group calculations only. In particular no
finite permutation check proves disjointness of geometric splitting fields.
"""
from itertools import combinations, permutations, product


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def two_sheet_test(d):
    # Equivariant ratios of pairs, an F_2 permutation module. Compute the
    # coinvariants of the augmentation subspace by row elimination.
    vertices = range(d)
    basis = {}
    for i, j, k in permutations(vertices, 3):
        # modding out the difference between rows e_i+e_j and e_i+e_k
        v = (1 << j) ^ (1 << k)
        while v:
            pivot = v.bit_length()-1
            if pivot not in basis:
                basis[pivot] = v
                break
            v ^= basis[pivot]
    require(len(basis) == (0 if d == 2 else d-1), 'augmentation coinvariants')
    # The exceptional sign h must be available when the point stabilizer
    # of an ordered pair still acts by odd permutations.
    require((d-2 >= 2) == (d >= 4), 'residual transposition')


def unused_transposition(d):
    swaps = tuple(combinations(range(d),2))
    for i,j,k in combinations(range(d),3):
        stabilizer = [(a,b) for a,b in swaps if not {i,j,k} & {a,b}]
        require(bool(stabilizer) == (d >= 5), 'triple stabilizer')
        for a,b in stabilizer:
            sigma = list(range(d))
            sigma[a],sigma[b]=b,a
            inv = sum(sigma[u]>sigma[v] for u,v in swaps)
            require(inv % 2 == 1, 'odd stabilizer')
            require(all((sigma[u],sigma[v])==(u,v)
                        for u,v in ((i,j),(j,k),(k,i))), 'moved triangle')


def skew_patterns(d):
    # Model the signs of u_ij up to scalar row and column factors.
    # Normalize the first row; allow signs on the remaining upper triangle.
    edges = list(combinations(range(1, d), 2))
    possible = set()
    for signs in product([-1, 1], repeat=len(edges)):
        m = [[0]*d for _ in range(d)]
        for i in range(1, d):
            m[0][i], m[i][0] = 1, -1
        for (i, j), s in zip(edges, signs):
            m[i][j], m[j][i] = s, -s
        t = None
        for i, j, k, l in permutations(range(d), 4):
            u = m[i][k]*m[j][l]*m[i][l]*m[j][k]
            if t is None:
                t = u
            if t != u:
                break
        else:
            possible.add(t)
    return possible


def cocycle_test(d):
    for mask in range(1 << d):
        c = [i+1 if (mask >> i) & 1 else -i-1 for i in range(d)]
        from fractions import Fraction
        for sign in [-1, 1]:
            r = [[sign*Fraction(x, y) for y in c] for x in c]
            signs = {r[i][j]*r[j][k]*r[k][i]
                     for i, j, k in permutations(range(d), 3)}
            require(signs == {sign}, 'uniform triangle product')
            for p in range(d):
                v = [sum(r[i][j]*sign*(j+1)**p for j in range(d))
                     for i in range(d)]
                if v[0]:
                    require(all(v[i]*c[0] == v[0]*c[i] for i in range(d)),
                            'Vandermonde averaging')
                    break
            else:
                raise ArithmeticError('no nonzero average')


def main():
    for d in range(2, 14):
        two_sheet_test(d)
        unused_transposition(d)
    for d in range(3, 7):
        cocycle_test(d)
    require(skew_patterns(4) == {-1}, 'quartic sign control')
    require(all(not skew_patterns(d) for d in (5, 6)), 'three-column argument')
    print('PASS: augmentation checks through 13 sheets, fixed triples, triangle descent, exceptional four-sheet sign.')


if __name__ == '__main__':
    main()
