"""Exhaustive finite tests of the sign propagation rules on an abstract alphabet.

All simple graphs on three labels, all three choices of type for each label,
and words up to length six are used. The test assumes the geometric transport
and square-class lemmas. It does not check their proofs.
"""
from itertools import combinations, product
from functools import lru_cache


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def exercise(size, max_len):
    labels = tuple(range(size))
    pairs = list(combinations(labels, 2))
    words = [w for l in range(2, max_len+1) for w in product(labels, repeat=l)]
    checked = carried = toggled = 0
    for mask in range(1 << len(pairs)):
        adjacent = [0]*size
        for j, (x, y) in enumerate(pairs):
            if mask >> j & 1:
                adjacent[x] |= 1 << y
                adjacent[y] |= 1 << x

        @lru_cache(maxsize=None)
        def available(w):
            front, eligible = 0, (1 << size)-1
            for x in w:
                front |= eligible & (1 << x)
                eligible &= adjacent[x]
            return front

        def common_endpoints(w):
            return w[0] == w[-1] and all(adjacent[x] >> w[0] & 1 for x in w[1:-1])

        repeats = {w: sum(1 << x for x in set(w) if any(
            available(w[i+1:]) >> x & 1 for i, z in enumerate(w) if z == x))
                   for w in words}
        for w in words:
            for j, (x, y) in enumerate(zip(w, w[1:])):
                if adjacent[x] >> y & 1:
                    swap = w[:j]+(y, x)+w[j+2:]
                    require(available(w) == available(swap), 'frontier changed')
                    require(repeats[w] == repeats[swap], 'available repetition changed')
        for kind in product((2, 3, 4), repeat=size):
            quads = sum(1 << i for i, t in enumerate(kind) if t == 2)
            for w in words:
                if repeats[w] & quads:
                    continue
                checked += 1
                a, c = w[0], w[-1]
                states = {1 << a}
                for j, b in enumerate(w[1:-1], 1):
                    middle_tail = w[j+1:-1]
                    q = 1 << b
                    can_add = kind[b] == 2 or (kind[b] == 3 and q & available(middle_tail))
                    out = set()
                    for state in states:
                        if state & ~(adjacent[b] | (q & quads)):
                            continue
                        for nxt in ((state, state ^ q) if can_add else (state,)):
                            toggled += (nxt != state)
                            require(nxt >> a & 1, 'lost original sign on a reduced word')
                            for i in labels:
                                if nxt >> i & 1:
                                    require(not nxt & ~(adjacent[i] | (1 << i)), 'not a clique')
                            out.add(nxt)
                    states = out
                if 1 << c in states:
                    carried += 1
                    require(common_endpoints(w), 'false dependency at opposite ends')
                if common_endpoints(w):
                    require(1 << c in states, 'available repetition overlooked')
    require(checked and carried and toggled, 'empty test class')
    return checked, carried, toggled


def main():
    counts = exercise(3, 6)
    # Leaving equal quadratic labels unmerged would allow the initial
    # quadratic sign to be canceled by the next identical letter.
    first = 1 << 0
    require(first ^ (1 << 0) == 0, 'unreduced negative control')
    print('PASS: %d labeled words, %d endpoint repetitions, %d extra toggles.' % counts)


if __name__ == '__main__':
    main()
