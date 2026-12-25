import sympy as sp
from collections import Counter
from itertools import product
gm=lambda p,q:(p[0]*q[0]+p[1]*q[1],p[0]*q[1]+p[1]*q[0]+p[1]*q[1]); ga=lambda p,q:(p[0]+q[0],p[1]+q[1])
o=(0,0);e=(1,0);ph=(0,1);n=lambda p:(-p[0],-p[1]);pi=(-1,1)
ico=[(o,e,ph),(o,e,n(ph)),(e,ph,o),(e,n(ph),o),(ph,o,e),(n(ph),o,e)]
dod=[(e,e,e),(e,e,n(e)),(e,n(e),e),(e,n(e),n(e))]
for s in (pi,n(pi)): dod+=[(o,ph,s)]
# remaining six dodecahedron lines are truncated in the paste: cyclic images are the standard completion; try both cyclic directions
def form(v,w):
    r=o
    for a,b in zip(v,w): r=ga(r,gm(a,b))
    return r
phi=(1+sp.sqrt(5))/2
val=lambda p:float(p[0]+p[1]*phi)
base=[(o,ph,s) for s in (pi,n(pi))]
comp=[]
for v in base: comp+=[v,(v[2],v[0],v[1]),(v[1],v[2],v[0])]
comp2=[]
dodF=dod[:4]+comp
print('sq',{form(v,v) for v in ico},{form(v,v) for v in dodF},'lines',len(ico),len(dodF))
print('ico rows',{tuple(sorted(Counter(round(abs(val(form(v,w))),6) for w in ico).items())) for v in ico})
print('dod rows',{tuple(sorted(Counter(round(abs(val(form(v,w))),6) for w in dodF).items())) for v in dodF})
print('cross rows',{tuple(sorted(Counter(round(abs(val(form(v,w))),6) for w in dodF).items())) for v in ico})
s5=sp.sqrt(5)
al=sp.sqrt((5+2*s5)/15); be=sp.sqrt((5-2*s5)/15)
A=(1+5/(125*s5))/6; B=(1+sp.Rational(6,3**7)+3*(s5/3)**7)/10; C=(al**7+be**7)/2
E=(A*B-C**2)/(A+B-2*C); w=(B-C)/(A+B-2*C)
bd=-sp.Rational(162950051766899,98874621984027660)-sp.Rational(55977839235063,3295820732800922)*al+sp.Rational(807564144277293,6591641465601844)*al**2+sp.Rational(411466298097915,3295820732800922)*al**3
print(sp.N(E,40));print(sp.N(bd,40));print('w ico',sp.N(w,20))
# exact in Q(alpha): 45a^4-30a^2+1=0; sqrt5=(15a^2-5)/2; beta = 1/(sqrt45*... ) : alpha*beta = sqrt(5)/15 -> beta=sqrt5/(15 a)
x=sp.symbols('x'); m=sp.Poly(45*x**4-30*x**2+1,x,domain='QQ'); print('min poly irreducible',m.is_irreducible)
red=lambda p:sp.Poly(p,x,domain='QQ').rem(m)
r5=red((15*x**2-5)/2); assert red((r5*r5).as_expr())==sp.Poly(5,x,domain='QQ')
inv=lambda p:sp.Poly(sp.invert(p.as_expr(),m.as_expr(),x),x,domain='QQ')
b=red((r5*inv(sp.Poly(x,x,domain='QQ'))).as_expr()/15)
print('beta^2 = (5-2sqrt5)/15:',red((b*b).as_expr()-(5-2*r5.as_expr())/15).is_zero)
P=lambda p,k: red((p**k).as_expr())
i5=inv(r5)
Ae=red((1+5*P(i5,7).as_expr())/6); Be=red((1+sp.Rational(6,3**7)+3*P(r5,7).as_expr()/3**7)/10); Ce=red((P(sp.Poly(x,x,domain='QQ'),7).as_expr()+P(b,7).as_expr())/2)
den=red((Ae+Be-2*Ce).as_expr()); Ee=red((Ae*Be-Ce*Ce).as_expr()); Ex=red((Ee*inv(den)).as_expr()); print('E in Q(alpha):',Ex.all_coeffs())
bp=sp.Poly(-sp.Rational(162950051766899,98874621984027660)-sp.Rational(55977839235063,3295820732800922)*x+sp.Rational(807564144277293,6591641465601844)*x**2+sp.Rational(411466298097915,3295820732800922)*x**3,x,domain='QQ')
print('EXACT equal to pasted constant:',(Ex-bp).is_zero); wx=red(((Be-Ce)*inv(den)).as_expr()); print('w_ico in Q(alpha)',wx.all_coeffs())
print('uniform 1/8; design 5/14:',sp.N(sp.Rational(25,196)*A+sp.Rational(81,196)*B+sp.Rational(90,196)*C,30))
