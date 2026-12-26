"""Integer checks for replays, product tents and the contact test."""
from itertools import product
from math import prod
from random import Random


def cube(z, s):
    return set(product(*(range(a-s+1, a+s) for a in z)))


def nearby(z):
    return [tuple(a+step*(j == i) for j, a in enumerate(z))
            for i in range(len(z)) for step in (-1, 1)]


def entry(lines, x, j):
    if j >= len(lines[x]):
        return (0, nearby(x)[1])  # terminating tail
    return lines[x][j]


def legal(lines):
    state = {x: 1 for x in lines}
    jumps = dict.fromkeys(state, 0)
    asleep = set()
    while True:
        x = next((y for y in lines if state[y] and y not in asleep), None)
        if x is None:
            return state, jumps
        sleep, dest = entry(lines, x, jumps[x])
        if sleep and state[x] == 1:
            asleep.add(x)
            continue
        jumps[x] += 1
        state[x] -= 1
        if dest in state:
            state[dest] += 1
            asleep.discard(dest)


def replay(lines, sites, k):
    u = dict.fromkeys(sites, 0)
    while True:
        incoming = dict.fromkeys(sites, 1)
        for x, count in (u | k).items():
            for j in range(count):
                y = entry(lines, x, j)[1]
                if y in sites:
                    incoming[y] += 1
        state = {x: entry(lines, x, incoming[x]-1)[0] for x in sites}
        v = {x: incoming[x]-state[x] for x in sites}
        assert all(v[x] >= u[x] for x in sites)
        if v == u:
            return state, u
        u = v


def tent(lines, z, s, sites, k, state, u):
    m = 2*len(z)

    def w(x):
        return prod(max(0, s-abs(i-j)) for i, j in zip(z, x))

    imports = sum(w(entry(lines, x, j)[1])
                  for x in k for j in range(k[x]))
    defect = {x: m*w(x)-sum(map(w, nearby(x))) for x in sites}
    assert min(defect.values()) >= 0
    noise = sum(m*(w(entry(lines, x, j)[1])-w(x))+defect[x]
                for x in sites for j in range(u[x]))
    total = sum(state[x]*w(x) for x in sites)
    assert m*total == (m*(s**(2*len(z))+imports)
                       - sum(u[x]*defect[x] for x in sites)+noise)
    return m*total, m*imports, noise


def main():
    rng = Random(10342)
    tested = comparisons = 0
    for d, length in [(2, 6), (3, 5)]:
        domain = list(product(range(length), repeat=d))
        for _ in range(10):
            lines = {x: [(rng.getrandbits(1), rng.choice(nearby(x)))
                         for _ in range(16)] for x in domain}
            state, u = legal(lines)
            for s in (2, 3):
                for z in product(range(s-1, length-s+1), repeat=d):
                    sites = cube(z, s)
                    ext = {y for x in sites for y in nearby(x)
                           if y not in sites and y in lines}
                    k = {y: u[y] for y in ext}
                    arrived, v = replay(lines, sites, k)
                    assert all(arrived[x] == state[x] and v[x] == u[x]
                               for x in sites)
                    base, inputs, m = tent(lines, z, s, sites, k, arrived, v)
                    tested += 1
                    for sign in (-1, 1):
                        trial = {x: max(0, k[x]+2*sign) for x in ext}
                        out, r = replay(lines, sites, trial)
                        val, given, e = tent(lines, z, s, sites, trial, out, r)
                        assert all(sign*(r[x]-u[x]) >= 0 for x in sites)
                        assert sign*(val-base) <= abs(given-inputs)+abs(e-m)
                        comparisons += 1

                    def barrier(x):
                        return 42 + sum(3*i*a-a*a for i, a in enumerate(x))

                    for x in sites:
                        assert (2*d*barrier(x) -
                                sum(map(barrier, nearby(x))) == 2*d)
    print("Exact cube replays", tested)
    print("One-sided tent comparisons", comparisons)
    print("Discrete paraboloid curvatures checked on all replay sites")


if __name__ == "__main__":
    main()
