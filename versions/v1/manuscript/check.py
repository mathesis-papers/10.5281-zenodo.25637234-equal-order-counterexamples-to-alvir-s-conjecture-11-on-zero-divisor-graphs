"""Finite checks for the zero-divisor graphs in Sections 1 to 3."""
from collections import Counter
from itertools import product


def small(n, parts):
    annihilators = {x: frozenset(y for y in range(n) if x*y % n == 0)
                    for x in range(n)}
    vertices = {x: a for x, a in annihilators.items() if x and len(a) > 1}
    assert sum(len(a) == 1 for a in annihilators.values()) == 12
    assert sorted(Counter(vertices.values()).values()) == parts
    for x, y in product(vertices, repeat=2):
        assert (x*y % n == 0) == (vertices[x] != vertices[y])
    print(n, "residues,", len(vertices), "vertices, parts", parts, "and 12 regular elements")


def block(orders, expected):
    # Labels 1 through q-1 stand for the nonzero elements of each field.
    # Zero products depend only on the zero coordinates.
    weights = Counter(tuple(i for i, v in enumerate(x) if v)
                      for x in product(*(range(q) for q in orders)))
    assert sum(weights.values()) == 14400
    assert weights.pop(()) == 1 and weights.pop(tuple(range(5))) == 4032
    assert len(weights) == 30 and sum(weights.values()) == 10367
    counts = Counter()
    for s, w in weights.items():
        degree = sum(m for t, m in weights.items() if set(s).isdisjoint(t))
        counts[degree] += w
    assert counts[7199] == expected
    print(orders, "vertices of degree 7199 =", counts[7199])


def candidates(t):
    # No restriction on the number of factors or use of the classification table.
    n, u = 14400**t, 4032**t
    qs = sorted(p**j for p, e in [(2, 6), (3, 2), (5, 2)]
                for j in range(1, e*t+1) if u % (p**j-1) == 0)

    def visit(n, u, i):
        if n == 1:
            if n == u == 1:
                yield ()
            return
        for j in range(i, len(qs)):
            q = qs[j]
            if q > n:
                break
            if n % q == 0 and u % (q-1) == 0:
                for tail in visit(n//q, u//(q-1), j):
                    yield (q,) + tail

    return set(visit(n, u, 0))


def supports(qs):
    # Count tuples by the product of field orders on their support.
    counts = Counter({1: 1})
    for q in qs:
        counts.update({d*q: w*(q-1) for d, w in counts.items()})
    return counts


def recover(delta, maximum, multiplicity):
    # Request only the entries specified in Proposition 3.
    n = (delta+1)*(maximum+1)
    residual = n
    orders = []
    for p in (2, 3, 5):
        m = 0
        while residual % p == 0:
            residual //= p
            m += 1
        local = []
        budget = m
        for j in range(1, m//2 + 1):
            q = p**j
            total = multiplicity(n//q - 1)
            copies, remainder = divmod(total - supports(local)[q], q-1)
            assert not remainder and copies >= 0
            local.extend([q]*copies)
            budget -= j*copies
        if budget:
            assert budget > m//2
            local.append(p**budget)
        orders.extend(local)
    assert residual == 1
    return tuple(sorted(orders))


def classify(t):
    n = 14400**t
    orders = candidates(t)
    full = {2**x * 3**y * 5**z - 1 for x, y, z in
            product(range(6*t+1), range(2*t+1), range(2*t+1))} - {0, n-1}
    expected = set()
    counts = Counter(len(qs) for qs in orders)
    complete = Counter()
    for length in range(1, 10*t+1):
        r = 5*t-length
        assert counts[length] == max(0, t+1-2*abs(r))
        for h in range(max(-r, 2*r), min(t, t+r)+1):
            vector = (h+r, h-2*r, h-r, t+r-h, 2*(t-h), h, 2*(t-h), h)
            assert min(vector) >= 0 and sum(vector) == length
            sizes = (2, 4, 8, 64, 3, 9, 5, 25)
            expected.add(tuple(sorted(q for q, k in zip(sizes, vector)
                                      for _ in range(k))))
    assert orders == expected
    for qs in orders:
        c = supports(qs)
        assert c.pop(1) == 1 and c.pop(n) == 4032**t
        degrees = {n//s-1: w for s, w in c.items()}
        assert sum(degrees.values()) == n-4032**t-1
        assert recover(min(degrees), max(degrees),
                       lambda degree: degrees.get(degree, 0)) == qs
        r = 5*t-len(qs)
        assert degrees.get(n//2-1, 0) == qs.count(25)+r == qs.count(2)
        assert (set(degrees) == full) == (2 in qs and 3 in qs)
        if set(degrees) == full:
            complete[len(qs)] += 1
    assert complete[5*t] == t-1
    print("t =", t, "total =", len(orders), "full =", sum(complete.values()),
          "by factor count (all, full) =",
          {k: (counts[k], complete[k]) for k in sorted(counts)})


def f4(a, b):
    # Two-bit polynomials over F2, reduced modulo X^2 + X + 1.
    c = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
    return c ^ 7 if c & 4 else c


def converse():
    for name, elements, zero, mul, expected in [
        ("Z/9Z", range(9), 0, lambda x, y: x*y % 9, (2, 2, 1, 6)),
        ("F2 x F2", list(product(range(2), repeat=2)), (0, 0),
         lambda x, y: (x[0]*y[0], x[1]*y[1]), (2, 0, 2, 1)),
        ("F4[X]/(X^2)", list(product(range(4), repeat=2)), (0, 0),
         lambda x, y: (f4(x[0], y[0]), f4(x[0], y[1]) ^ f4(x[1], y[0])),
         (3, 3, 1, 12)),
        ("F2[X,Y]/(X,Y)^2", list(product(range(2), repeat=3)), (0, 0, 0),
         lambda x, y: (x[0]*y[0], x[0]*y[1] ^ x[1]*y[0],
                       x[0]*y[2] ^ x[2]*y[0]), (3, 3, 1, 4))
    ]:
        ann = {x: frozenset(y for y in elements if mul(x, y) == zero)
               for x in elements}
        v = [x for x in elements if x != zero and len(ann[x]) > 1]
        assert all(y in ann[x] for x in v for y in v if x != y)
        actual = (len(v), sum(x in ann[x] for x in v),
                  len({ann[x] for x in v}), sum(len(a)==1 for a in ann.values()))
        assert actual == expected
        print(name, "complete graph: vertices, loops, classes, regular", actual)


def sharpness():
    pairs = 0
    for p in (3, 5, 7):
        for m in range(2, 13):
            n = 2*p**m

            def data(qs):
                c = supports(qs)
                del c[1], c[n]
                deg = {n//s-1: w for s, w in c.items()}
                assert min(deg) == 1 and max(deg) == p**m-1
                return [deg.get(n//p**i-1, 0) for i in range(1, m//2+1)]

            assert not any(data((2, p**m)))
            for j in range(1, m//2+1):
                v = data((2, p**j, p**(m-j)))
                assert v[j-1] == (p**j-1)*(2 if 2*j == m else 1)
                assert sum(v) == v[j-1]
                pairs += 1
    print("Example 4: pairs =", pairs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use standard Python mode with assertions enabled.")
    small(21, [2, 6])
    small(26, [1, 12])
    block((2, 4, 8, 9, 25), 1)
    block((3, 3, 5, 5, 64), 0)
    converse()
    for t in range(1, 6):
        classify(t)
    sharpness()
