# R14: the cancelled formulas for w1(p)-w0 against the direct quotient
import mpmath as mp; mp.mp.dps=60; R=mp.mpf; s5=mp.sqrt(5)
al,be=mp.sqrt((5+2*s5)/15),mp.sqrt((5-2*s5)/15)
D={'E7':(4,R(8)/11,[[(1,1),(32,R(1)/2)],63],[[(1,1),(27,R(1)/3)],28],[[(3,1/mp.sqrt(3))],7]),'R3':(6,R(5)/14,[[(1,1),(5,1/s5)],6],[[(1,1),(6,R(1)/3),(3,s5/3)],10],[[(1,al),(1,be)],2])}
for n,(a,w0,A,B,C) in D.items():
    G=lambda t,q:R(0) if t==1 else t**a*(mp.expm1(q*mp.log(t))-q/2*mp.expm1(2*mp.log(t)))/(q*(2-q))
    av=lambda X,f:sum(c*f(t) for c,t in X[0])/X[1]; worst=0
    for q in [R(10)**-8]+[R(k)/10 for k in range(1,20)]+[2-R(10)**-8]:
        r=2-q; f=lambda t:R(t)**(a+q); x,y,z=av(A,f),av(B,f),av(C,f); direct=(y-z)/(x+y-2*z)-w0
        g=[av(X,lambda t:G(R(t),q)) for X in (A,B,C)]; k=[sum(c*av(X,lambda t:R(t)**e) for c,X in zip((1,1,-2),(A,B,C))) for e in (a,a+2)]
        eg0=(g[0]-g[2])*w0+(g[2]-g[1])*(1-w0); ege=g[0]+g[1]-2*g[2]
        new=q*r*(-eg0/(r/2*k[0]+q/2*k[1]+q*r*ege)) if n=='R3' else r*(-eg0/(k[1]/2+r*ege)); worst=max(worst,abs(new-direct))
    print(n,'largest difference',mp.nstr(worst,3),' ka',mp.nstr(k[0],5))
