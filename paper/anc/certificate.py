"""Exact standalone audit. Run python -I -B certificate.py in this directory.
No numerical logarithms. A dictionary {p: q} represents sum q log(p) for primes p.
"""
from fractions import Fraction as F
from collections import defaultdict, deque

if not __debug__:
    raise RuntimeError("Enable assertions. Do not use -O.")


def dot(x, y):
    assert len(x) == len(y)
    return sum(a*b for a, b in zip(x, y))


def mv(A, v):
    return [dot(row, v) for row in A]


def build(T, M, weights):
    k = len(weights)
    Q = [[F(x) for x in a+b] for a, b in (list(zip(T, M)) + list(zip(M, T)))]
    p = [F(x)/(2*sum(weights)) for x in weights] * 2
    assert len(Q) == 2*k and sum(p) == 1 and min(p) > 0
    assert all(len(row) == 2*k and sum(row) == 0 for row in Q)
    assert all(dot(p, col) == 0 for col in zip(*Q))
    for i in range(2*k):
        for j in range(i):
            assert min(Q[i][j], Q[j][i]) >= 0
            assert bool(Q[i][j]) == bool(Q[j][i])
    return Q, p


def four(a, b, c, d):
    return build([[-a-c, a], [b, -b-d]], [[0, c], [d, 0]], [b+d, a+c])


def laws_equal(first, second):
    """Close the terminal column under Q and both sign projectors by exact elimination."""
    A, a = first
    B, b = second
    m, n = len(a), len(b)
    initial = a + [-x for x in b]
    plus = ([1]*(m//2)+[0]*(m//2)+[1]*(n//2)+[0]*(n//2))
    pending = deque([[F(1)]*(m+n)])
    basis = {}
    while pending:
        v = pending.popleft()
        assert dot(initial, v) == 0, "different word expectation"
        for j, w in basis.items():
            if v[j]:
                v = [x-v[j]*y for x, y in zip(v, w)]
        if not any(v):
            continue
        j = next(i for i, x in enumerate(v) if x)
        v = [x/v[j] for x in v]
        basis[j] = v
        pending.append(mv(A, v[:m])+mv(B, v[m:]))
        pending.append([x*t for x, t in zip(v, plus)])
        pending.append([x*(1-t) for x, t in zip(v, plus)])
    return len(basis)


def add_integer(out, factor, n):
    assert n >= 1
    p = 2
    while p*p <= n:
        while n % p == 0:
            out[p] += factor
            n //= p
        p += 1
    if n > 1:
        out[n] += factor


def add_log(out, factor, ratio):
    ratio = F(ratio)
    add_integer(out, factor, ratio.numerator)
    add_integer(out, -factor, ratio.denominator)


def cost(chain):
    Q, p = chain
    k = len(p)//2
    out = defaultdict(F)
    parts = [defaultdict(F), defaultdict(F)]
    for i in range(2*k):
        for j in range(i):
            f, g = p[i]*Q[i][j], p[j]*Q[j][i]
            if not (f or g):
                continue
            assert min(f, g) > 0
            add_log(out, f-g, f/g)
            add_log(parts[int(i//k != j//k)], f-g, f/g)
    return tuple({x: y for x, y in sorted(obj.items()) if y} for obj in (out, *parts))


def stats(a, b, c, d, delta):
    S, s2 = a+b+c+d, c*d
    mu = F(a*d+b*c+2*s2, S)
    assert delta > 0 and delta**2 == mu**2-s2
    K = S*mu-2*s2
    assert K > S*delta
    return S, mu, s2, (K+S*delta)/(K-S*delta)


def moments(chain):
    Q, p = chain
    k = len(p)//2
    T = [row[:k] for row in Q[:k]]
    v = [F(1)]*k
    res = []
    for _ in range(3):
        v = mv(T, v)
        res.append(2*dot(p[:k], v))
    return res


def check():
    control = four(4, 2, 1, 3)
    assert stats(4, 2, 1, 3, 1) == (10, 2, 3, 6)
    assert moments(control) == [-2, 3, 4]
    assert cost(control) == ({2: 1, 3: 1}, {2: 1}, {3: 1})
    print("Control passed. Derivatives -2, 3, 4. Total log(6).")
    target = four(32, 2, 10, 40)
    trial = build([[-106, 96, 0], [42, -104, 42], [0, 3, -43]],
                  [[0, 0, 10], [0, 20, 0], [40, 0, 0]], [83, 99, 116])
    S, mu, s2, R = stats(32, 2, 10, 40, 15)
    assert (S, mu, s2, R) == (84, 25, 400, 64)
    assert moments(target) == moments(trial)
    dim = laws_equal(target, trial)
    assert dim == 4
    print("Exact direct-sum word check passed. Dimension", dim)
    # Negative control. A balanced extra edge per sign preserves p and the
    # switching rates, but it changes the law. The word test must detect it.
    wrong = build([[-222, 96, 116], [42, -104, 42], [83, 3, -126]],
                  [[0, 0, 10], [0, 20, 0], [40, 0, 0]], [83, 99, 116])
    assert wrong[1] == trial[1]
    assert moments(wrong)[:2] == moments(target)[:2]
    assert moments(wrong)[2] != moments(target)[2]
    try:
        laws_equal(target, wrong)
    except AssertionError as error:
        assert str(error) == "different word expectation"
    else:
        raise AssertionError("word test accepted the negative control")
    print("Balanced-edge negative control rejected.")
    Q, p = trial
    g = [10, 20, 40]
    assert mv(Q, g*2) == [-S*(x-mu) for x in g]*2
    assert mv([row[3:] for row in Q[:3]], g) == [s2]*3
    assert dot(p, g*2) == mu
    U = defaultdict(F)
    add_log(U, 15, R)
    assert dict(U) == cost(target)[0] == {2: 90}
    total, inside, visible = cost(trial)
    assert total == {2: F(13335,149)}
    assert U[2]-total[2] == F(75,149) > 0
    print("Prime log coefficients. U", dict(U), "sigma", total)
    print("Same sign", inside, "opposite signs", visible)
    print("Strict gap = 75/149 log(2).")


if __name__ == "__main__":
    check()



def slice_test(c,b):
    c,b = F(c),F(b)
    h = 4*c+b
    m = 9*(2*c+b)/(2*(28*c+9*b))
    low,high = F(1,2)-2*m/3,F(1,2)-m/3
    l,r = 3*(3*c+b),3*b/2
    trial = build([[-l-c,l,0],[h,-2*h-2*c,h],[0,r,-r-4*c]],
                  [[0,0,c],[0,2*c,0],[4*c,0,0]],[low,m,high])
    target = four(3*c+b,b,c,4*c)
    assert laws_equal(target,trial)==4
    out=defaultdict(F)
    add_log(out,3*c/2*(24*c+7*b)/(28*c+9*b),8*(3*c+b)/b)
    assert {i:v for i,v in out.items() if v}==cost(trial)[0]

if __name__=="__main__":
    for c,b in [(10,2),(1,F(1,5)),(7,F(1,8)),(1,2)]:
        slice_test(c,b)
    print("Cost and law identities for d = 4c passed.")
