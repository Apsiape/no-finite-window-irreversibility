"""Independent rational spot checks of the extensions. No imports from local files.
Run python -I -B families.py. The level rule uses unnormalized weights per sign.
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Assertions are required.")


def asymmetric(c, d, b, x, u):
    # Two endpoints per sign. Verify the identities in the four-cycle proof.
    c, d, b, x, u = map(F, (c,d,b,x,u))
    m, delta = (d+c)/2, (d-c)/2
    a, S = b+d-c, 2*(b+d)
    rho, R = d/c, d*a/(c*b)
    def drift(z):
        return z*z-S*z+S*m-c*d
    y, v = c*d/u, c*d/x
    assert x < m < y and u < m < v
    p = [(y-m)/(2*(y-x)), (m-x)/(2*(y-x)),
         (v-m)/(2*(v-u)), (m-u)/(2*(v-u))]
    fw = [drift(x)/(y-x), y, drift(u)/(v-u), v]
    bw = [-drift(y)/(y-x), u, -drift(v)/(v-u), x]
    assert min(fw+bw) > 0
    J = [p[i]*fw[i]-p[(i+1)%4]*bw[i] for i in range(4)]
    z, w = (x-c)/(d-x), (u-c)/(d-u)
    t = rho*z*w
    assert J == [delta*(1+t)/(2*(1-t))]*4
    cycle = F(1)
    for f, g in zip(fw, bw):
        cycle *= f/g
    value = F(1)
    for h, k in [(x,z), (u,w)]:
        assert R*rho*k*k < 1
        factor = R*(1-rho*k*k/R)/(1-R*rho*k*k)
        assert factor == -c*d*drift(h)/(h*h*drift(c*d/h))
        value *= factor
    assert cycle == value


def ladder(b, radii):
    # radii excludes the exact endpoint, added below. All inputs rational.
    b = F(b)
    r = [F(x) for x in radii]+[F(0)]
    n = len(r)
    assert (4*n)**2 <= 104**2, "Exceeds the finite test size"
    assert 0 < b <= r[-2]**2 and 0 < r[0] <= F(1,16)
    assert all(0 < r[i] <= r[i-1]/2 for i in range(1,n-1))
    q = [F(1)]
    for z in r[:-1]:
        q.append(8*z*q[-1])
    y = [3-z for z in r]
    x = [3/z for z in y]
    rho2 = [z*z for z in r[:-1]]+[b]
    E = [y[i+1]-y[i] for i in range(n-1)]+[F(0)]
    D = [x[i]-x[i+1] for i in range(n-1)]+[F(0)]
    J = [4*a*z for a,z in zip(q,r)]
    t = [q[i+1]*rho2[i+1]/(4*E[i]) for i in range(n-1)]+[F(0)]
    S = 6+2*b
    def drift(z):
        return (3-z)**2+2*b*(2-z)

    # Internal stationary fluxes in one sign, scaled by twice the total mass W.
    h = [[F(0)]*(2*n) for _ in range(2*n)]
    mass, g = [], []
    for i in range(n):
        gap = y[i]-x[i]
        assert 0 <= t[i] <= J[i]/32
        # Previous index -1 is the terminal edge with zero currents.
        B = ((J[i]+t[i])*E[i]-t[i-1]*E[i-1]-q[i]*drift(y[i]))/gap
        C = (J[i-1]+t[i-1])*D[i-1]-t[i]*D[i]
        p = (gap*(q[i]*y[i]+B+J[i]-J[i-1])+C)/(S*(2-x[i]))
        A = (p*drift(x[i])-C)/gap
        assert q[i]/2 <= p <= 2*q[i]
        assert q[i]/2 <= A <= 8*q[i]
        assert q[i]*rho2[i]/4 <= B <= 5*q[i]*rho2[i]
        k = 2*i
        mass.extend([p,q[i]])
        g.extend([x[i],y[i]])
        h[k][k+1],h[k+1][k] = A,B
        if i+1 < n:
            h[k+1][k+3],h[k+3][k+1] = J[i]+t[i],t[i]
            h[k+2][k],h[k][k+2] = J[i]+t[i],t[i]
            assert (J[i]+t[i])/t[i] <= 4/rho2[i+1]
    assert sum(u*z for u,z in zip(mass,g)) == 2*sum(mass)
    # Reconstruct the entire labeled generator, without using any drift estimates.
    m = 2*n
    Q = [[F(0)]*(2*m) for _ in range(2*m)]
    for i in range(2*m):
        k = i % m
        for j in range(m):
            Q[i][i-k+j] = h[k][j]/mass[k]
        Q[i][(i-k+m)%(2*m)+(k^1)] = g[k]
        Q[i][i] = -sum(Q[i])
    weights = mass*2
    for i,row in enumerate(Q):
        assert sum(row) == 0 and -row[i] <= 21
        assert all((v > 0) == (Q[j][i] > 0) and v >= 0
                   for j,v in enumerate(row) if i != j)
        assert sum(Q[j][i]*w for j,w in enumerate(weights)) == 0
        assert sum(v*z for v,z in zip(row,g*2)) == -S*(g[i%m]-2)
        assert sum(v*g[j%m] for j,v in enumerate(row) if j//m != i//m) == 3
    # Outward upper bound in units log 2 from rational ceilings of log2 ratios.
    bound = F(0)
    for i,row in enumerate(Q):
        for j in range(i):
            f,rev = weights[i]*row[j],weights[j]*Q[j][i]
            if f == rev:
                continue
            a = max(f,rev)/min(f,rev)
            k = a.numerator.bit_length()-a.denominator.bit_length()
            k += int(a > 2**k)
            assert 2**(k-1) < a <= 2**k
            bound += abs(f-rev)*k
    return 2*m, bound/sum(weights)


if __name__ == "__main__":
    for c,d,b in [(1,3,2),(10,40,2),(2,5,1)]:
        for i in range(-3,4):
            for j in range(-3,4):
                asymmetric(c,d,b,c+F(i,50),c+F(j,50))
    print("147 four-cycle tests passed.")
    for e in (8,9,16,31,32,33,40,64,120,256,1024,4096):
        # Exact instance of the tower recurrence, no evaluation of a third tower.
        r = [F(1,16)] if e <= 32 else [F(1,16),F(1,65536)]
        size, upper = ladder(F(1,2**e),r)
        assert upper <= 172
        if e >= 32:
            size8, bound8 = ladder(F(1,2**e),[F(2,e)])
            assert size8 == 8 and bound8 <= F(2,3)*(194+16*e.bit_length())
        print("b=2^(-%d), %d states, sigma <= %d log(2)" % (e,size,-(-upper//1)))
    # Stress-test many levels with geometrically spaced radii.
    for k in (2,5,12,25):
        r = [F(1,2**(4+i)) for i in range(k)]
        size, upper = ladder(r[-1]**2,r)
        assert upper <= 172
        print("Geometric schedule passed with",size,"states.")
