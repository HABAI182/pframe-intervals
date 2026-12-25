import mpmath as mp, random
exec(open('t4.py').read().split('random.seed(1)')[0]); exec("def fall_ders"+open('t4.py').read().split("def fall_ders")[1].split("for a,rho in")[0])
mp.mp.dps=40; random.seed(2); bad=0; ratio=0; N=0
B={a:float(rem(a,fmpq(1,16),12,0).upper()) for a in(4,6)}
for _ in range(400):
    a=random.choice([4,6]); rho=mp.mpf(1)/16; q0=(2*random.randrange(16)+1)*rho; t=mp.mpf(10)**(-mp.mpf(random.uniform(0,4))); L=mp.log(t)
    # power series of G in q around q0 : -t^a sum_k L^(k+2)/(k+2)! h_k(0,2,q), h_k=sum_j 2^(k-j) q^j ; q-Taylor coefficients of order >12 give the remainder directly
    zs=(-1,mp.mpf(37)/100,1); R=[mp.mpf(0)]*3
    f=lambda q:sum(L**(k+2)/mp.factorial(k+2)*sum(mp.mpf(2)**(k-j)*q**j for j in range(k+1)) for k in range(0,0))
    # derivative in q of order n of -[0,2,q]e^{Ls}: use  -[0,2,q]e^{Ls} = t^-a G ; G = (e^{qL}-1-(q/2)(e^{2L}-1))/(q(2-q))
    g=lambda q:(mp.expm1(q*L)-q/2*mp.expm1(2*L))/(q*(2-q))
    # exact Taylor polynomial by partial fractions 1/(q(2-q)) = (1/q+1/(2-q))/2 and series products
    n=13; e=[mp.exp(q0*L)*L**i/mp.factorial(i) for i in range(n)]; num=[e[0]-1-q0/2*mp.expm1(2*L),e[1]-mp.expm1(2*L)/2]+e[2:]
    iv=[((-1)**i/q0**(i+1)+1/(2-q0)**(i+1))/2 for i in range(n)]; c=[sum(num[i]*iv[k-i] for i in range(k+1)) for k in range(n)]
    for z in zs:
        q=q0+rho*z
        if q<=0 or q>=2: continue
        T=sum(c[k]*(rho*z)**k for k in range(n)); r=abs(g(q)-T)*t**a; N+=1; bad+=r>B[a]; ratio=max(ratio,float(r)/B[a])
print('true degree-12 Taylor remainder of G_p against the bound:',N,'tests, violations',bad,', largest ratio %.3f'%ratio)
