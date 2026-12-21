"""Interval certificates for the triangle. Run python -I -B triangle.py."""
if not __debug__: raise RuntimeError("Assertions required")
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

# Each log is enclosed in integer units of 2^-80. Range reduction and the
# positive series 2 atanh(t), 0<=t<=1/3, 27 terms; tail < one unit.
U=1<<80
assert 2*U*F(1,3)**55/(55*(1-F(1,9))) < 1
def small(x):
    assert 1<=x<=2
    t=(x-1)/(x+1)
    n,d=t.numerator,t.denominator
    a,b=n,d
    l=0
    for j in range(1,55,2):
        l+=2*U*a//(b*j)
        a*=n*n
        b*=d*d
    return l,l+28
L2=small(F(2))
@lru_cache(maxsize=32768)
def bounds(x):
    assert x>0
    if x<1:
        l,h=bounds(1/x)
        return -h,-l
    k=x.numerator.bit_length()-x.denominator.bit_length()
    if 1<<k>x: k-=1
    l,h=small(x/(1<<k))
    return F(l+k*L2[0],U), F(h+k*L2[1],U)
def kl(terms):
    l=h=F(0)
    for w,x in terms:
        assert w>=0
        if w:
            a,b=bounds(x)
            l+=w*a
            h+=w*b
    return l,h
def fmt(z,n=9):
    m=10**n
    def s(k):
        return ('-' if k<0 else '')+str(abs(k)//m)+'.'+str(abs(k)%m).zfill(n)
    return '['+s(z[0]*m//1)+', '+s(-(-z[1]*m//1))+']'

def residual_check(m):
    # All hidden increment/refresh histories. A path is compressed to error
    # coefficients of b_* and ell. No asymptotic numerical extrapolation.
    n=0
    def rec(signs,steps,flags):
        nonlocal n
        s=signs[-1]
        if len(steps)<m:
            rec(signs+[s],steps+[s],flags+[0])
            for t,d in product([1,-1],[1,-1,0]):
                rec(signs+[t],steps+[d],flags+[1])
            return
        n+=1
        B=F(signs[0]+signs[-1],2)
        L=0
        for i,d in enumerate(steps):
            if signs[i]!=signs[i+1]: continue
            if d==signs[i]: L+=d
            else: B+=signs[i]
        bhat=F(steps[0]+steps[-1],2)+sum(steps[i-1] for i in range(1,m-1)
            if steps[i-1]==steps[i+1]!=steps[i])
        pairs=sum(flags[i]*flags[j] for i in range(m) for j in range(i+1,min(i+3,m)))
        assert abs(L-sum(steps))<=2*sum(flags)
        assert abs(B-bhat)<=2*(flags[0]+flags[-1])+3*pairs
    for s in [1,-1]: rec([s],[],[])
    assert n==2*7**m
    return n
p=F(3,4)
def prob(word,e):
    # A reset increment is uniform independently of all signs.
    v=[p,1-p]
    for d in word:
        v=[v[i]*(1-e)*(d==s)+sum(v)*e*weight/3 for i,(s,weight) in enumerate(((1,p),(-1,1-p)))]
    return sum(v)
def test(e,k):
    pp=prob((1,1),e)
    r=prob((1,),e)
    u=prob((1,-1,1),e)
    v=prob((1,-1),e)+prob((-1,1),e)
    h=2*pp-1-(r-pp)
    # h(t+1-exp(-t)) - u(t+exp(t)-1) - v(t/2+exp(t/2)-1), t=2 log k.
    f=2*h-2*u-v
    c=h*(1-F(1,k*k))-u*(k*k-1)-v*(k-1)
    assert f>0
    return tuple(f*x+c for x in bounds(F(k)))
def minimum_flags(n):
    # every interior change must be incident to a reset edge index
    counts=[0]*(n+1)
    from itertools import combinations
    for r in range(n+1):
        for S in combinations(range(2*n+1),r):
            if all(i in S or i+1 in S for i in range(2*n)):
                counts[r]+=1
                assert S==tuple(range(1,2*n,2))
    assert counts==[0]*n+[1]

def split(e, p, a, shifts):
    """Joint flows indexed by source, destination, observed increment."""
    q, w = 1-p, p-a
    assert q<=a<=p
    mu = (a,q,w) if w else (p,q)
    order = range(len(mu))
    sign = (1,-1,1)
    theta = (1,0,2)
    dirs = (1,-1,0)
    assert len(mu)**2*len(dirs)<=27
    G = {(i,j,d): mu[i]*((1-e)*(i==j and d==sign[i])+e*mu[j]/3)
         for i,j,d in product(order,order,dirs)}
    if shifts:
        assert w and len(shifts)==3
        for d,t in zip(dirs,shifts):
            for i,j in product((0,2), repeat=2):
                G[i,j,d] += t if i==j else -t
    assert min(G.values())>0
    for i in order:
        assert sum(G[i,j,d] for j in order for d in dirs)==mu[i]
        assert sum(G[j,i,d] for j in order for d in dirs)==mu[i]
        for d,s in product(dirs, (1,-1)):
            # All increment-labelled rows, including stays, lump exactly.
            val = sum(G[i,j,d] for j in order if sign[j]==s)/mu[i]
            assert val==(1-e)*(d==s==sign[i])+e*(p if s==1 else q)/3
    cost = kl((g,g*mu[theta[i]]/(mu[i]*G[theta[j],theta[i],-d]))
              for (i,j,d),g in G.items())
    alpha = kl((mu[i],mu[i]/mu[theta[i]]) for i in order)
    if a==q:
        assert alpha[0]<=0<=alpha[1] and all(mu[i]==mu[theta[i]] for i in order)
    return cost

if __name__=='__main__':
    e = F(1,65536)
    q = 1-p
    lo = test(e,415)
    hi = split(e,p,q,(-e/64,e*(1-e)/24,F(0)))
    one = split(e,p,q,(F(0),e*(1-e)/24,F(0)))
    paired = split(e,p,p,None)
    J = kl([(p-q,p/q)])
    assert J[1] < F(55,100)
    for interval, left, right in [
        (lo,F('6.0307241751'),F('6.0307241752')),
        (hi,F('6.2382294279'),F('6.2382294280')),
        (one,F('6.2382324891'),F('6.2382324892')),
        (paired,F('0.00000685940004'),F('0.00000685940005'))]:
        assert left<interval[0]<=interval[1]<right
    print('Four positions',fmt(lo,10))
    print('Two shifts',fmt(hi,10))
    print('One shift',fmt(one,10))
    print('Paired rate',fmt(paired,14))
    for bias in [F(3,5), F(3,4), F(9,10)]:
        for a in [1-bias,F(1,2),bias]:
            for n in [8,12,16]:
                noise = F(1,2**n)
                shift = noise*(1-noise)*a*(bias-a)/3
                split(noise,bias,a,(0,shift,0) if shift else None)
    for n in range(1,10):
        minimum_flags(n)
    print('Unique minimum refresh placements through n=9.')
    assert 2*sum(7**m for m in range(1,6))==39214
    print('Local score histories:',sum(residual_check(m) for m in range(1,6)))
