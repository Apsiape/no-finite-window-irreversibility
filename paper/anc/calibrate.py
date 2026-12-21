"""Rational bounds on the target-independent constants for affine word scores.
Run with python -I -B calibrate.py. Small examples only, exponential enumeration.
A nonempty rational score dictionary lists words of one length (missing scores = 0).
"""
from fractions import Fraction as F
from itertools import permutations, product
from math import prod

def guard(count, size):
    if count * size > 900_000_000:
        raise MemoryError("preflight refused")

def simplex(parts, total):
    if parts == 1:
        yield (total,)
    else:
        for a in range(total+1):
            for b in simplex(parts-1,total-a):
                yield (a,)+b

def ln_bounds(x,m):
    # atanh series after reduction to [1,2]. Absolute remainder is geometric.
    assert x>0
    def series(v):
        z = (v-1)/(v+1)
        s = 2*sum(z**(2*j+1)/(2*j+1) for j in range(m))
        return s,s+2*z**(2*m+1)/((2*m+1)*(1-z*z))
    x=F(x)
    e = x.numerator.bit_length()-x.denominator.bit_length()
    if x < F(2)**e:
        e-=1
    l,h = series(x/F(2)**e)
    a,b = series(F(2))
    return l+min(e*a,e*b),h+max(e*a,e*b)

def ratio(a,b):
    # Interval for a nonnegative numerator over its row sum.
    return (min(F(1),a[0]/b[1]) if b[1] else F(0),
            min(F(1),a[1]/b[0]) if b[0] else F(1))

def scalar_lower(u,v,tangents):
    return max((a*u[int(a<0)]+b*v[int(b<0)]) for a,b in tangents)

def upper_cost(P,Q,m):
    return sum(x*ln_bounds(x/y,m)[1] for x,y in zip(P,Q))

def bounds(N,alphabet,score,price,j):
    """An enclosing interval at a single mesh. Intersect across j for nested bounds."""
    assert N>=1 and j>=1 and price>0 and score and alphabet
    length=len(next(iter(score)))
    assert length>0 and all(len(w)==length for w in score)
    assert all(x in alphabet for w in score for x in w)
    guard(j*j+N*N+length+len(score)+len(alphabet),4096*(1+j))
    price=F(price)
    q=2**j
    ratios={F(a,b) for a in range(1,j+1) for b in range(1,j+1)}
    tangents=[(ln_bounds(t,j)[0],1-t) for t in ratios]
    base = min([F(0)]+list(score.values()))
    top = max([F(0)]+list(score.values()))
    def val(w):
        return F(score.get(w,0))
    # Each constant process is an admissible one-state machine.
    low = max(val((a,)*length) for a in alphabet)
    high = low
    for n in range(1,N+1):
        I=range(n)
        def exp_score(f,p,K):
            return base+sum((val(tuple(f[i] for i in path))-base)*p[path[0]]*
                prod(K[i*n+h] for i,h in zip(path,path[1:]))
                for path in product(I,repeat=length))
        for nums in simplex(n*n,q):
            row=[sum(nums[i*n:i*n+n]) for i in I]
            col=[sum(nums[i::n]) for i in I]
            if any(abs(x-y)>2*n for x,y in zip(row,col)):
                continue
            flow=[F(x,q) for x in nums]
            mass=[F(x,q) for x in row]
            box=lambda x,w:(max(F(0),x-w),min(F(1),x+w))
            U=[box(x,F(1,q)) for x in flow]
            B=[box(x,F(n,q)) for x in mass]
            K=[ratio(U[i*n+h],B[i]) for i in I for h in I]
            exact = row==col and min(nums)>0
            if exact:
                kernel=[flow[i*n+h]/mass[i] for i in I for h in I]
            for th in permutations(I):
                if any(th[th[i]]!=i for i in I):
                    continue
                J=[th[h]*n+th[i] for i in I for h in I]
                R=[ratio(U[J[i*n+h]],B[th[i]]) for i in I for h in I]
                cost_lo = price*sum(scalar_lower(B[i],B[th[i]],tangents) for i in I)
                cost_lo += sum(B[i][0]*scalar_lower(K[i*n+h],R[i*n+h],tangents)
                               for i in I for h in I)
                if exact:
                    rev=[flow[J[i*n+h]]/mass[th[i]] for i in I for h in I]
                    cost_hi = price*upper_cost(mass,[mass[t] for t in th],j)
                    cost_hi += sum(mass[i]*upper_cost(kernel[i*n:i*n+n],rev[i*n:i*n+n],j) for i in I)
                for f in product(alphabet,repeat=n):
                    if any(f[th[i]]!=f[i] for i in I):
                        continue
                    eu = exp_score(f,[x[1] for x in B],[x[1] for x in K])
                    high=max(high,min(top,eu)-cost_lo)
                    if exact:
                        low=max(low,exp_score(f,mass,kernel)-cost_hi)
    assert low<=high
    return low, high

if __name__=="__main__":
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec=80
        for x in [F(1,7), F(1,2), F(5,3), F(7), F(1)]:
            a,b=ln_bounds(x,12)
            dec=lambda v:Decimal(v.numerator)/Decimal(v.denominator)
            assert dec(a)<=dec(x).ln()<=dec(b)
    # Exact support constant for 01 is 1/2 by stationarity and alternation.
    # The grid lower bound only uses strictly positive flows, hence may be lower.
    for j in (2,3,4):
        l,h=bounds(2,(0,1),{(0,1):1},F(1,2),j)
        assert l<=F(1,2)<=h
        print("01 test, level",j,"certified interval",l,h)
    assert bounds(1,(0,1),{(0,1):1},1,3)==(0,0)
    assert bounds(2,(0,1),{(0,):1},2,2)==(1,1)
    print("analytic one-state and constant-output controls, independent decimal log checks PASS")
