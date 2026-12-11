"""Integer inequalities for distance distributions of a path in the nine-cube."""
from itertools import combinations_with_replacement
from math import comb, factorial

N = 9
TRI = [
    (a, b, c) for a, b, c in combinations_with_replacement(range(1, N + 1), 3)
    if c <= a + b and (a + b + c) % 2 == 0 and a + b + c <= 2 * N
]
LOCAL = [p for p in TRI if sum(p) <= 10 and max(p) <= 5]


def tkey(triple):
    return 't' + ''.join(map(str, triple))


Y = [f'y{i}' for i in range(N)]
D = [f'd{i}' for i in range(N + 1)]
T = list(map(tkey, TRI))
F = [f'f{i}' for i in range(22 + len(LOCAL))]
# Each row uses scalar counts Y, D, T, plus linear coefficients F for the
# local features and one constant coefficient fc for each occupied face type.
KEYS = Y + D + T + ['fc'] + F


def intersection(a, i, j):
    """Count all possible base vertices at distances i,j from a fixed pair."""
    if (i + j - a) % 2 or i + j < a or abs(i - j) > a or i + j + a > 2*N:
        return 0
    return comb(a, (a + i - j)//2) * comb(N - a, (i + j - a)//2)


def triple_key(a, i, j):
    if min(a, i, j) == 0:
        return D[max(a, i, j)]
    return tkey(sorted((a, i, j)))


def add(row, key, value):
    row[key] = row.get(key, 0) + value


def kraw(level, d):
    return sum((-1)**a * comb(d, a) * comb(N - d, level - a)
               for a in range(max(0, level + d - N), min(d, level) + 1))


def base_rows(m):
    """Return named rows (is_inequality, coefficients, right_side)."""
    rows = {}

    def eq(name, row, bound):
        rows[name] = (False, row, bound)

    def le(name, row, bound):
        rows[name] = (True, row, bound)

    eq('sum-y', {key: 1 for key in Y}, 512 - m)
    eq('degree-y', {key: i for i, key in enumerate(Y)}, 7*m + 2)
    eq('faces', {'fc': 1}, 2016)
    for t in range(4):
        eq(f'path{t}', {F[t]: 1}, comb(N - t, 5 - t) * (m - t))
    for j in range(6):
        row = {key: -comb(i, j) * comb(N-i, 5-j) for i, key in enumerate(Y)}
        row[F[4 + j]] = 1
        eq(f'outside{j}', row, 0)
    for d in range(2, 6):
        eq(f'face-dist{d}', {D[d]: -comb(N-d, 5-d), F[10 + d - 2]: 1}, 0)
    eq('sum-d', {key: 1 for key in D}, m*m)
    eq('d0', {D[0]: 1}, m)
    eq('d1', {D[1]: 1}, 2*(m - 1))
    eq('parity', {key: (-1)**i for i, key in enumerate(D)}, m % 2)
    for j in range(1, N + 1):
        le(f'fourier{j}', {key: -kraw(j, i) for i, key in enumerate(D)},
           -(m % 2) * comb(N, j))
    le('C3', {Y[8]: 10, Y[7]: 4, Y[6]: -1}, 2*m + 96)

    for t in (4, 5):
        eq(f'path{t}', {F[t + 10]: 1}, 210*(m - t))
    feature = 16
    for t in range(1, 4):
        for d in range(2, 6 - t):
            le(f'walk{t}-{d}hi', {D[d]: -420, F[feature]: 1}, 0)
            le(f'walk{t}-{d}lo', {D[d]: 420, F[feature]: -1}, 420*t*comb(N, d))
            feature += 1

    for index, triple in enumerate(LOCAL):
        a, b, c = triple
        directions = sum(triple)//2
        orders = 6 if a == c else 2 if a == b or b == c else 1
        key = tkey(triple)
        eq('face-' + key, {key: -comb(N-directions, 5-directions),
                           F[22 + index]: orders}, 0)

    for a in range(N + 1):
        marginal = {D[a]: -m}
        neighbors = {}
        for i in range(N + 1):
            for j in range(N + 1):
                capacity = intersection(a, i, j)
                if capacity == 0:
                    continue
                key = triple_key(a, i, j)
                add(marginal, key, 1)
                if i == 1:
                    add(neighbors, key, 1)
                if min(i, j, a) and i <= j:
                    le(f'capacity{a}-{i}-{j}', {key: 1, D[a]: -capacity}, 0)
        eq(f'triple-marg{a}', marginal, 0)
        add(neighbors, D[a], -2)
        le(f'neighbor{a}hi', neighbors, 0)
        le(f'neighbor{a}lo', {key: -value for key, value in neighbors.items()},
           2*comb(N, a))
    return rows


def falling(n, k):
    return factorial(n)//factorial(n - k) if n >= k else 0


def sos_entries(k, complement):
    """Yield coefficients of the Gram matrix for a selected or exterior base."""
    for i in range(k, N + 1 - k):
        for j in range(k, N + 1 - k):
            row = {}
            for a in range(N + 1):
                capacity = intersection(a, i, j)
                if not capacity:
                    continue
                t = (i + j - a)//2
                coefficient = sum(
                    (-1)**(k - h) * comb(k, h) *
                    falling(t, h) * falling(N - i - j + t, h) *
                    falling(i - t, k - h) * falling(j - t, k - h)
                    for h in range(k + 1)
                )
                if complement:
                    add(row, D[a], coefficient * capacity)
                    coefficient = -coefficient
                add(row, triple_key(a, i, j), coefficient)
            yield i, j, row


def sos_row(k, complement, weights):
    assert 0 <= k <= 4 and complement in (0, 1) and len(weights) == N + 1 - 2*k
    assert all(type(c) is int for c in weights)
    total = {}
    for i, j, row in sos_entries(k, complement):
        for key, value in row.items():
            add(total, key, -weights[i-k] * weights[j-k] * value)
    return True, total, 0
