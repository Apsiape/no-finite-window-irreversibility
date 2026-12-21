"""Exact comparison for masked ternary positions. Run python -I -B check_shares.py."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import defaultdict
from math import prod

def guard(count, bytes_each=1536):
    if count * bytes_each > 900_000_000:
        raise MemoryError("preflight refused")

Z = (0,1,2)   # stay, plus, minus
pi = (F(1,4), F(1,2), F(1,4))
def table(N):
    c,a,b = pi
    h = F(1,2*N-1)
    y = h*(a-b)/(2**N-1)
    x,z = 2**N*y, b*h-y
    H = [[c-x-y,x,y],[x,a-x-z,z],[y,z,b-y-z]]
    assert H[1][1]==a*(1-h) and H[2][2]==b*(1-h)
    assert min(map(min,H))>0 and tuple(map(sum,H))==pi
    assert all(H[i][j]==H[j][i] for i in Z for j in Z)
    assert (a-b)*(1-h)+2*(x-y)*N == F(1,2)
    return [[H[i][j]/pi[i] for j in Z] for i in Z]

def log2ratio(x):
    a,b = x.numerator, x.denominator
    assert a & (a-1) == b & (b-1) == 0
    return a.bit_length()-b.bit_length()

def kl(p):
    return sum(v*log2ratio(v/p[w[::-1]]) for w,v in p.items())

def raw(n,d,P):
    guard(3**n)
    # Enumerator uses transition rows, not the entropy identities.
    for increments in product(Z, repeat=n-1):
        p = F(1,3)
        for j,x in enumerate(increments):
            p *= pi[x] if j<d else P[increments[j-d]][x]
        for a in Z:
            pos = [a]
            for x in increments:
                pos.append((pos[-1]+x)%3)
            yield tuple(pos),p

def masked(n,L,d,P):
    # Generate entire blocks, then truncate BOTH ends; unknown phase is summed out.
    period = L+1
    count = (n+2*period-2)//period
    guard(period*3**(L*count))
    law = defaultdict(F)
    for start in range(period):
        m = (n+start+period-1)//period
        for pos,v in raw(m,d,P):
            mass = v/(period*3**((L-1)*m))
            for pads in product(Z,repeat=(L-1)*m):
                word = []
                for j,a in enumerate(pos):
                    pad = pads[j*(L-1):(j+1)*(L-1)]
                    word += [3,*pad,(a-sum(pad))%3]
                law[tuple(word[start:start+n])] += mass
    assert sum(law.values())==1
    return law

def check_queue(P,d):
    # Positive generator for the high process, using the noisy predictors.
    eta = min(map(min,P))/(2*d)
    def E(j,x):
        return [(1-j*eta)*(x==y)+j*eta/3 for y in Z]
    def mix(j,row):
        return [(z-j*eta/3)/(1-j*eta) for z in row]
    for j in range(1,d+1):
        for row in [pi]+[P[i] if j==d else E(j+1,i) for i in Z]:
            q = mix(j,row)
            assert min(q)>0 and sum(q)==1
            assert [sum(q[x]*E(j,x)[y] for x in Z) for y in Z]==list(row)
    guard(3**(2*d+1))
    Q = list(product(Z,repeat=d))
    init = {w:prod(mix(j+1,pi)[i] for j,i in enumerate(w)) for w in Q}
    nxt = defaultdict(F)
    for w,v in init.items():
        for x in Z:
            for u in Q:
                flow = v*E(1,w[0])[x]*mix(d,P[x])[u[-1]]
                for j in range(d-1):
                    flow *= mix(j+1,E(j+2,w[j+1]))[u[j]]
                assert flow>0
                nxt[u]+=flow
    assert init==nxt

def marginal(p,J):
    ans = defaultdict(F)
    for w,v in p.items():
        ans[tuple(w[j] for j in J)]+=v
    return ans

if __name__=="__main__":
    for N in (3,6,13):
        P = table(N)
        for d in (2,3):
            check_queue(P,d)
            p = dict(raw(2*d+1,d,P))
            assert sum(p.values())==1 and kl(p)==F(d,2)
            switches = 1-sum(pi[i]*P[i][i] for i in Z)
            same = sum(v for w,v in p.items() if all((w[j+1]-w[j]-w[j+d+1]+w[j+d])%3==0 for j in range(d)))
            assert same == (1-switches)**d
    print("interlaced streams, exact log2 coefficients, positive predictors, repeat probability PASS")
    for n in range(1,12):
        L,d=2,2
        a,b = [masked(n,L,d,P) for P in ([pi]*3,table(4))]
        assert kl(a)==kl(b)==F(max(n-2*L,0),4*(L+1))
        for J in combinations(range(n),min(n,L)):
            assert marginal(a,J)==marginal(b,J)
        if n>=11:
            assert a!=b
    print("independent full enumeration through length 11: all pairs of sites, identical KL, distinct laws PASS")

def marker_check(L):
    # Build the complete edge table including both timing modes.
    guard(6*3**(L+1))
    p=L+1
    edges=defaultdict(F)
    th={}
    def share(i,j,w):
        z=(i,j,w)
        th[z]=(i,p-j,w[::-1])
        return z
    for i in Z:
        past=(i,0,"P")
        future=(i,0,"F")
        th[past]=future
        th[future]=past
        for w in product(Z,repeat=L):
            if sum(w)%3!=i:
                continue
            mass=F(1,3**L*p)
            for phase in range(1,L):
                edges[share(i,phase,w),share(i,phase+1,w)]+=mass
            edges[share(i,L,w),past]+=mass/2
            edges[future,share(i,1,w)]+=mass/2
            for j in Z:
                edges[share(i,L,w),(j,0,"F")]+=mass*pi[(j-i)%3]/2
                edges[(j,0,"P"),share(i,1,w)]+=mass*pi[(i-j)%3]/2
    left,right=defaultdict(F),defaultdict(F)
    for (u,v),a in edges.items():
        left[u]+=a
        right[v]+=a
    assert left==right and sum(left.values())==1
    for u,a in left.items():
        assert th[th[u]]==u and left[th[u]]==a
        if u[1]:
            assert u[2][u[1]-1]==th[u][2][th[u][1]-1]
    rate=sum(a*log2ratio(a/edges[th[v],th[u]]) for (u,v),a in edges.items())
    assert rate==F(1,4*p)

if __name__=="__main__":
    for L in (2,3,4):
        marker_check(L)
    print("marker modes: stationary flows, displayed reflection, zero snapshot and exact low rate PASS")

def label_check(d,N):
    """Marker labels use d-1 differences on each side of the common site."""
    P=table(N)
    L=2
    period=L+1
    empty=None
    pair=defaultdict(F)
    pair[empty,empty]=F(period-1,period)
    def label(pos):
        return tuple((b-a)%3 for a,b in zip(pos,pos[1:]))
    for word,v in raw(2*d,d,P):
        pair[label(word[:d]),label(word[d:])]+=v/period
    left,right=defaultdict(F),defaultdict(F)
    for (u,v),a in pair.items():
        left[u]+=a
        right[v]+=a
    assert left==right and sum(left.values())==1
    diag=sum(pi[i]*P[i][i] for i in Z)
    assert sum(v for (a,b),v in pair.items() if a!=b)==(1-diag**(d-1))/period
    def rev(t):
        return empty if t==empty else tuple(-i%3 for i in reversed(t))
    assert sum(v*log2ratio(v/left[rev(u)]) for u,v in left.items())==F(d-1,4*period)

if __name__=="__main__":
    for d in (2,3):
        for N in (3,6,13):
            label_check(d,N)
    print("labels including non-marker phases: both marginals, disagreement and reversal KL PASS")
