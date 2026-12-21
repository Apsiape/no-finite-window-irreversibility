"""Exact, small checks. Run with python -I -B check_binary.py."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import prod

def guard(count, size=1024):
    if count * size > 900_000_000:
        raise MemoryError("preflight refused")
    return count

def words(n):
    guard(2**n)
    return product((-1, 1), repeat=n)

def distribution(r, n, t, odd):
    # Multiply chronological conditionals. A dictionary retains exact masses.
    result = {}
    for x in words(n):
        p = F(1, 2**min(n,r))
        for j in range(r,n):
            m = x[j-r+1] if odd else 1
            p *= (1 + t*x[j-r]*x[j]*m)/2
        result[x] = p
    assert sum(result.values()) == 1
    return result

def log_as_multiple(p, q, ratio):
    # Log(p/q) expressed exactly in units log(ratio).
    if p == q:
        return 0
    if p < q:
        return -log_as_multiple(q,p,ratio)
    m = 0
    while p > q:
        q *= ratio
        m += 1
    assert p == q
    return m

def kl(p, ratio):
    return sum(v*log_as_multiple(v,p[w[::-1]],ratio) for w,v in p.items())

def profiles(p, cut, backward):
    by_context = defaultdict(list)
    for w,v in p.items():
        by_context[(w[::-1] if backward else w)[:cut]].append(v)
    return {x:sorted(v/total for v in a) for x,a in by_context.items() for total in [sum(a)]}

def check_lift(r, t, odd):
    # Independently build edges by shifting in an independent sign with known bias.
    rate, incoming = F(0), defaultdict(F)
    flow = {}
    for u in words(r):
        for e in (-1,1):
            b = u[0] * e * (u[1] if odd else 1)
            v = u[1:]+(b,)
            value = (1+t*e)/2**(r+1)
            flow[u,v] = value
            incoming[v] += value
    assert len(incoming) == 2**r and set(incoming.values()) == {F(1,2**r)}
    for (u,v),f in flow.items():
        for j in {(r-1)//2, r//2}:
            assert u[j] == u[::-1][r-1-j] and v[j] == v[::-1][r-1-j]
        rate += f*log_as_multiple(f, flow[v[::-1], u[::-1]], (1+t)/(1-t))
    return rate

def memory_checks():
    for r in (3,4,5):
        for t in (F(1,3),F(3,5),F(15,17)):
            ratio = (1+t)/(1-t)
            assert check_lift(r,t,True) == t/2 and check_lift(r,t,False) == 0
            for n in range(1,r+5):
                a,b = [distribution(r,n,t,o) for o in (False,True)]
                assert kl(a,ratio) == 0
                assert kl(b,ratio) == max(n-r,0)*t/2
                if n <= r:
                    assert a == b and len(set(b.values())) == 1
                for cut in range(n):
                    for rev in (True, False):
                        assert profiles(a,cut,rev) == profiles(b,cut,rev)
    print("binary orders 3,4,5: direct KL, hidden edge KL, stationarity, conditional profiles PASS")

def rank(rows):
    basis = {}
    for x in rows:
        while x:
            j = x.bit_length()-1
            if j not in basis:
                basis[j] = x
                break
            x ^= basis[j]
    return len(basis)

def parity_checks():
    for L in range(4,9):
        guard(2**(2*L),512)
        s = ((1<<L)-1) ^ 2
        sr = ((1<<L)-1) ^ (1<<(L-2))
        good = [x for x in range(1<<L) if (x&s).bit_count()%2==0]
        bad = [x for x in range(1<<L) if (x&s).bit_count()%2]
        # Every marginal, including nonconsecutive choices, via explicit tables.
        for mask in range(1<<L):
            if mask.bit_count() > L-2:
                continue
            for block in (good,bad):
                counts = defaultdict(int)
                for x in block:
                    counts[x&mask] += 1
                assert len(counts) == 2**mask.bit_count() and len(set(counts.values())) == 1
        # Count violations in each shifted test on two full, clean, forward blocks.
        for d in range(L):
            count = sum((((x | (y<<L)) >> d) & sr).bit_count()%2 for x in good for y in good)
            assert count * 2 == len(good)**2
        # Independent check of their joint probability using binary linear algebra.
        length = (2*L+1)*L
        rows = [s<<(j*L) for j in range(2*L+1)]
        tests = [sr<<(L+2*L*d+d) for d in range(L)]
        assert all(x.bit_length()<=length for x in tests)
        assert rank(rows+tests) - rank(rows) == L
        for phase in range(L):
            assert any(u == sr << j for u in tests for j in range(L+phase,length-L+1,L))
    print("parity lengths 4..8: every small marginal, two-block counts, whole-event rank and offsets PASS")

if __name__ == "__main__":
    memory_checks()
    parity_checks()


def explicit_eta(t,r,size=2):
    # Lemma 4.5: the largest power of two at most min p/(4(r-1)(|Y|-1)); here min p=(1-t)/2.
    bound=(1-t)/2/(4*(r-1)*(size-1))
    eta=F(1)
    while eta>bound:
        eta/=2
    return eta

def positive_conjugacy(r,t,odd,eta=F(1,32),require=True):
    # Column smoothing on old letters and its exact inverse, applied one axis at a time.
    guard(4*(2**r)**2)
    states=list(words(r))
    K={}
    for u in states:
        for w in states:
            coeff = u[1] if odd else 1
            K[u,w]=(1+t*u[0]*w[-1]*coeff)/2 if u[1:]==w[:-1] else F(0)
    def action(D, axis, inv, which):
        alpha=eta**(axis+1)
        if inv:
            alpha=-alpha/(1-alpha)
        out={}
        for key,v in D.items():
            x=key[which]
            flip=x[:axis]+(-x[axis],)+x[axis+1:]
            other=(flip,key[1]) if which==0 else (key[0],flip)
            out[key]=(1-alpha/2)*v+alpha/2*D[other]
        return out
    KT=K
    for j in range(r-1):
        KT=action(KT,j,False,1)
    H=KT
    for j in range(r-1):
        H=action(H,j,True,0)
    lowest=min(H.values())
    if not require:
        return lowest
    assert lowest>0
    assert all(sum(H[u,w] for w in states)==sum(H[w,u] for w in states)==1 for u in states)
    for j in range(r-1):
        H=action(H,j,False,0)
    assert H==KT
    return lowest

if __name__=="__main__":
    for r in (3,4,5):
        for odd in (False,True):
            positive_conjugacy(r,F(3,5),odd)
            # The rules of Theorem A: t=(2^j-1)/(2^j+1), so that (1+t)/(1-t)=2^j.
            for j in range(1,9):
                t=F(2**j-1,2**j+1)
                assert (1+t)/(1-t)==2**j
                positive_conjugacy(r,t,odd,explicit_eta(t,r))
    # Control: the fixed choice 1/32 is too coarse at t=63/65.
    assert positive_conjugacy(3,F(63,65),True,F(1,32),require=False)<0
    print("positive realizations at t=3/5 and at t=(2^j-1)/(2^j+1), j<=8, with the explicit eta of Lemma 4.5:"
          " entry signs, both margins and exact intertwining PASS")

def parity_chain(L,eps,eta):
    """Full advance/reset rule and its stationary reverse on short words."""
    guard(2*(L*2**L)**2)
    states=[(w,j) for w in words(L) for j in range(L)]
    def word_mass(w,skip):
        parity=prod(x for i,x in enumerate(w) if i!=skip)
        return (1-eps if parity==1 else eps)/2**(L-1)
    def kernel(x,y,skip):
        (w,j),(v,h)=x,y
        fresh=word_mass(v,skip)
        advance=(h==(j+1)%L)*(fresh if h==0 else int(w==v))
        return eta*fresh/L+(1-eta)*advance
    def mirror(x):
        return x[0][::-1],L-1-x[1]
    pi={x:word_mass(x[0],1)/L for x in states}
    incoming=defaultdict(F)
    assert sum(pi.values())==1
    for x in states:
        row=F(0)
        u=mirror(x)
        assert u[0][u[1]]==x[0][x[1]]
        for y in states:
            prob=kernel(x,y,1)
            assert prob>0
            row+=prob
            incoming[y]+=pi[x]*prob
            assert pi[x]*prob==pi[y]*kernel(mirror(y),u,L-2)
        assert row==1
    assert incoming==pi

if __name__=="__main__":
    for L in (4,5):
        parity_chain(L,F(1,16),F(1,64))
    print("advance and reset: all transitions, stationarity and reversed parity PASS")
