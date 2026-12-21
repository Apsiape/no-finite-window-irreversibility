"""Check the identical-divergence example by rational matrix and word identities.
Run with python -I -B profile.py. No floating point or external dependencies.
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter

if not __debug__:
    raise RuntimeError("Assertions required")

S=(0,1,-1)
w={1:F(1,2),-1:F(1,4),0:F(1,4)}
a,b=w[1],w[-1]
def flows(N):
    h=F(1,2*N-1)
    y=h*(a-b)/(2**N-1)
    x=2**N*y
    z=b*h-y
    H={(1,0):x,(-1,0):y,(1,-1):z}
    H.update({(j,i):v for (i,j),v in H.items()})
    H.update({(i,i):w[i]-sum(H[i,j] for j in S if j!=i) for i in S})
    assert min(H.values())>0
    assert all(H[i,j]==H[j,i] for i,j in H)
    assert all(sum(H[i,j] for j in S)==w[i] for i in S)
    assert H[1,1]/H[-1,-1]==2 and H[1,0]/H[0,-1]==2**N
    assert (H[1,1]-H[-1,-1])+2*N*(x-y)==2*(a-b)
    assert sum(v for (i,j),v in H.items() if i!=j)<=2*h
    return {(i,j):v/w[i] for (i,j),v in H.items()}
def likelihood(word,P,k):
    u=F(1)
    for j,d in enumerate(word):
        u*=w[d] if j<k else P[word[j-k],d]
    return u
def rho(word):
    return tuple(-i for i in reversed(word))
def check_log2(Q,rev,c):
    # all ratios are exact integer powers of 2
    s=F(0)
    assert sum(Q.values())==1
    for key,v in Q.items():
        r=v/Q[rev(key)]
        n=r.numerator.bit_length()-r.denominator.bit_length()
        assert F(2)**n==r
        s+=v*n
    assert s==c
def noisy(P,k):
    # E_t(u,d)=Pr(emission=d at coordinate t | latent symbol u)
    eta=min(P.values())/k
    E=[{(u,d):(1-t*eta)*(u==d)+t*eta/3 for u,d in product(S,repeat=2)}
       for t in range(1,k+1)]
    def factor(v,t):
        return tuple((v[d]-(t+1)*eta/3)/(1-(t+1)*eta) for d in S)
    def represent(v,t):
        r=dict(zip(S,factor(v,t)))
        assert min(r.values())>0 and sum(r.values())==1
        assert all(sum(r[u]*E[t][u,d] for u in S)==v[d] for d in S)
        return r
    shift=[{j:represent({d:E[t+1][j,d] for d in S},t) for j in S}
           for t in range(k-1)]
    fresh={d:represent({i:P[d,i] for i in S},k-1) for d in S}
    marg=[represent(w,t) for t in range(k)]
    assert max(3**(2*k+1),3**(3*k+1)) <= 2187
    states=list(product(S,repeat=k))
    pi={}
    T={}
    for i in states:
        pi[i]=F(1)
        for t in range(k): pi[i]*=marg[t][i[t]]
        for j in states:
            v=F(1)
            for t in range(k-1): v*=shift[t][i[t+1]][j[t]]
            for d in S: T[i,j,d]=v*E[0][i[0],d]*fresh[d][j[-1]]
    assert min(T.values())>0 and sum(pi.values())==1
    assert all(sum(T[i,j,d] for j in states for d in S)==1 for i in states)
    assert all(sum(pi[i]*T[i,j,d] for i in states for d in S)==pi[j] for j in states)
    mu={():pi}
    for m in range(1,2*k+2):
        nxt={}
        for word,z in mu.items():
            for d in S:
                nxt[word+(d,)]={j:sum(z[i]*T[i,j,d] for i in states) for j in states}
                assert sum(nxt[word+(d,)].values())==likelihood(word+(d,),P,k)
        mu=nxt
def folded(P,k):
    # Edge masses summed over position, which is uniform independently.
    # copy 0 stores the previous k increments, copy 1 the upcoming k.
    pi={(t,z):likelihood(z,P,k)/2 for z in product(S,repeat=k) for t in [0,1]}
    def flip(i):
        return (1-i[0],rho(i[1]))
    G={}
    for z in product(S,repeat=k+1):
        for t in [0,1]:
            G[(t,z[:-1]),(t,z[1:]),z[0 if t else -1]]=likelihood(z,P,k)/2
    out,incoming=Counter(),Counter()
    for (i,j,d),v in G.items():
        out[i]+=v
        incoming[j]+=v
    assert out==incoming==pi
    check_log2(pi,flip,k*(a-b))
    check_log2(G,lambda t:(flip(t[1]),flip(t[0]),-t[2]),(k+1)*(a-b))
if __name__=='__main__':
    for N in [3,8,64,256]:
        P=flows(N)
        for k in [1,2,3]:
            for m in range(1,7):
                M={u:likelihood(u,P,k) for u in product(S,repeat=m)}
                check_log2(M,rho,m*(a-b))
                if m==2*k:
                    rhoerr=sum(v for u,v in M.items() if u[:k]!=u[k:])
                    assert rhoerr<=F(2*k,2*N-1)
            folded(P,k)
            if N==8 and k<=2: noisy(P,k)
        print('N =',N,'k = 1,2,3: exact D_m = m log(2)/4 through m=6; folded lift OK')
    print('Strictly positive rational generator: N=8, k=1,2 checked by full state and word sums.')
def four_types(N):
    """Exact ME factorization, product-stationary queue and reflected edges."""
    P = flows(N)
    g, h = min(P.values())/4, F(1, 2*N-1)
    beta = b*h/(8*a)
    types = (1, -1, 0, '*')
    E = {}
    for i, row in zip(types, [(1-beta, beta, 0), (beta, 1-beta, 0),
                               (0, 0, 1), (1, 0, 0)]):
        for d, val in zip((1,-1,0), row):
            E[i,d] = g+(1-3*g)*val
    M = {}
    for d in S:
        v = {j:(P[d,j]-g)/(1-3*g) for j in S}
        if d == 0:
            row = [v[-1], v[-1], v[0], v[1]-v[-1]]
        else:
            u = [v[1]-g, v[-1]]
            row = [(x-beta*sum(u))/(1-2*beta) for x in u]+[v[0],g]
        assert min(row)>0 and sum(row)==1
        for j, val in zip(types, row):
            M[d,j] = val
    assert min(E.values())>0
    for i in types:
        assert sum(E[i,d] for d in S)==1
    for i,j in product(S,repeat=2):
        assert sum(M[i,t]*E[t,j] for t in types)==P[i,j]
    mass = {t:sum(w[d]*M[d,t] for d in S) for t in types}
    assert all(sum(mass[t]*E[t,d] for t in types)==w[d] for d in S)
    for k in [1,2,3]:
        assert 4**k*12 <= 768
        pis, edge, arriving = {}, {}, Counter()
        for u in product(types,repeat=k):
            z = F(1)
            for i in u:
                z *= mass[i]
            pis[u] = z
            for d,j in product(S,types):
                v = u[1:]+(j,)
                edge[u,d,v] = z*E[u[0],d]*M[d,j]
                arriving[v] += edge[u,d,v]
        assert arriving==pis and sum(pis.values())==1
        for (u,d,v),z in edge.items():
            assert pis[u]==pis[u[::-1]]
            i,j = u[0],v[-1]
            assert z/edge[v[::-1],-d,u[::-1]] == (
                mass[i]*E[i,d]*M[d,j]/(mass[j]*E[j,-d]*M[-d,i]))
    for j in (-1,1):
        assert E[j,-j]>=beta/2 and M[-j,j]>=beta

if __name__=='__main__':
    for N in [8,16,64,256]:
        four_types(N)
    print("Four predictive types: factorization and all reflected queue edges passed.")
