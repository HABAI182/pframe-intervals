# (1) divided-difference formula for G_p, (2) uniform Taylor remainder in p, (3) parity of the geometric truncation, (4) Bernstein conversion constants
from flint import arb, ctx, fmpq
from math import comb, factorial
import random
ctx.prec=300
def A(x): return arb(x) if not isinstance(x,fmpq) else arb(x)
def G_direct(t,a,p): q=p-a; r=a+2-p; return (t**p-(r/2)*t**a-(q/2)*t**(a+2))/(q*r)
def G_series(t,a,p,N=120):
    # -[a,a+2,p] of s->t^s = -sum_{n>=2} L^n/n! * h_{n-2}(a,a+2,p); centred at a : nodes 0,2,q
    L=t.log(); q=p-a; h=[arb(1)]; # complete homogeneous symmetric in (0,2,q)
    s=arb(0); 
    for n in range(0,N): hn=sum((arb(2)**i*q**(n-i) for i in range(n+1)),arb(0)); s+=L**(n+2)/factorial(n+2)*hn
    return -t**a*s
random.seed(1); worst=0
for _ in range(200):
    a=random.choice([4,6]); t=arb(random.uniform(.02,1)); p=arb(a)+arb(random.uniform(.001,1.999)); d=G_direct(t,a,p)-G_series(t,a,p); worst=max(worst,abs(float(d.mid())))
print('identity G_p(t) = -[a,a+2,p]t^s : largest difference',worst)
# (2)
def fall_ders(m,a): # max over s in [a,a+2] of |d^i/ds^i s(s-1)..(s-m+1)| : all roots < a so each derivative is increasing and positive -> value at a+2
    c=[1]
    for j in range(m): c=[(c[i-1] if i>0 else 0)-j*(c[i] if i<len(c) else 0) for i in range(len(c)+1)]
    out=[]
    for i in range(m+1): out.append(sum(x*(a+2)**k for k,x in enumerate(c))); c=[k*x for k,x in enumerate(c)][1:]
    return out
E_=arb(1).exp()
def sup(alpha,n): return (arb(n)/(alpha*E_))**n   # sup_{0<t<=1} t^alpha |log t|^n
def rem(a,rho,D,m):
    f=fall_ders(m,a); n=D+3
    return arb(rho)**(D+1)/factorial(D+3)*sum((comb(n,i)*f[i]*sup(a-m,n-i) for i in range(m+1)),arb(0))
for a,rho in ((4,fmpq(1,32)),(4,fmpq(1,16)),(6,fmpq(1,16))):
    print('a',a,'half width',rho,'degree 12 remainder of d^m G/dt^m, uniform in t in (0,1] and p in the closed cell:',['%.2e'%float(rem(a,rho,12,m).upper()) for m in range(4)])
# test of (2) against the true Taylor remainder at random points
import mpmath as mp; mp.mp.dps=60; bad=0; ratio=0
def Gm(t,a,p):
    L=mp.log(t); q=p-a; r=2-q
    return t**a*((mp.expm1(q*L)-q/2*mp.expm1(2*L))/(q*r))
for _ in range(60):
    a=random.choice([4,6]); rho=mp.mpf(1)/16; c=mp.mpf(a)+mp.mpf(random.choice([1,3,5,9,17,25]))/16; 
    if c-rho<=a: c+=mp.mpf(1)/1000
    t=mp.mpf(10)**(-mp.mpf(random.uniform(0,4))); co=mp.taylor(lambda p:Gm(t,a,p),c,12,radius=mp.mpf(1)/50,method='quad') if False else None
    # Taylor coefficients from the simplex integral: G^(n)(c)/n! = -L^(n+2)*t^a*I_n, by series
    L=mp.log(t); q=c-a
    def coef(n): # d^n/dq^n of -t^a sum_k L^(k+2)/(k+2)! h_k(0,2,q)
        return -t**a*mp.nsum(lambda k: L**(k+2)/mp.factorial(k+2)*sum(mp.mpf(2)**(k-j)*mp.binomial(j,n)*q**(j-n) for j in range(n,int(k)+1)),[n,n+150],method='d') if n<200 else 0
    cs=[coef(n) for n in range(13)]
    for z in (-1,mp.mpf('.37'),1):
        p=c+rho*z
        if abs(p-a)<1e-12: continue
        T=sum(cs[n]*(rho*z)**n for n in range(13)); R=abs(Gm(t,a,p)-T); B=float(rem(a,fmpq(1,16),12,0).upper()); ratio=max(ratio,float(R)/B); bad+=R>B
print('true remainder against the bound: violations',bad,' largest ratio %.3f'%ratio)
# (3)
def geo(z,n): return sum((-z)**j for j in range(n+1))
for n in (11,12,47,48):
    v=max((geo(fmpq(i,1000),n)*(1+fmpq(i,1000)) ,i) for i in range(-999,1001)); print('end cell, 1/q=1/(rho(1+z)): truncation degree',n,'max of (truncated series)/(true value) =',float(v[0].p)/float(v[0].q),'at z=',v[1]/1000,'lower bound' if v[0]<=1 else 'NOT a lower bound')
# (4) Bernstein coefficients of z^l on [-1,1], degree D
def bern(D,l): return [sum(fmpq((-1)**(l-i)*comb(j,i)*comb(D-j,l-i),comb(D,l)) for i in range(l+1) if i<=j and l-i<=D-j) for j in range(D+1)]
ok=True
for D in (12,47):
    for l in range(D+1):
        b=bern(D,l); ok&=max(abs(x) for x in b)<=1
        for z in (fmpq(-1),fmpq(-3,7),fmpq(1,3),fmpq(1)): x=(1+z)/2; ok&=sum((b[j]*comb(D,j)*x**j*(1-x)**(D-j) for j in range(D+1)),fmpq(0))==z**l
print('Bernstein formula exact for degrees 12 and 47, all coefficients of z^l in [-1,1]:',ok)
