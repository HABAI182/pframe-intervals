# fail-safety of the pasted interval operations when overflow, underflow or NaN occur: random expression trees with huge/tiny numbers against exact rationals
import random, math
from fractions import Fraction as F
inf=math.inf; nan=math.nan
def mn(a,b): return b if a!=a else a if b!=b else min(a,b)
def mx(a,b): return b if a!=a else a if b!=b else max(a,b)
dn=lambda x:x-(abs(x)*2.5e-16+1e-300); up=lambda x:x+(abs(x)*2.5e-16+1e-300)
def add(s,o):
    if o==(0,0): return s
    if s==(0,0): return o
    return dn(s[0]+o[0]),up(s[1]+o[1])
def mul(s,o):
    if s==(0,0) or o==(0,0): return (0.,0.)
    a,b,c,d=s[0]*o[0],s[0]*o[1],s[1]*o[0],s[1]*o[1]; return dn(mn(mn(a,b),mn(c,d))),up(mx(mx(a,b),mx(c,d)))
m=lambda s:mx(abs(s[0]),abs(s[1]))
random.seed(5); wrong=0; nans=0; mbad=0; N=0
def leaf():
    e=random.choice([0,0,150,200,300,-150,-200,-300,-310]); x=random.uniform(-9,9)*10.**e; y=x+abs(x)*random.choice([0,1e-15,.5]); 
    ex=F(x)+(F(y)-F(x))*F(random.randrange(0,5),4); return (x,y),ex
for _ in range(60000):
    s,ex=leaf()
    for _ in range(6):
        o,ey=leaf()
        if random.random()<.5: s,ex=add(s,o),ex+ey
        else: s,ex=mul(s,o),ex*ey
        N+=1
        if s[0]!=s[0] or s[1]!=s[1]: nans+=1
        lo_bad = s[0]==s[0] and (s[0]==inf or (abs(s[0])<inf and F(s[0])>ex)); hi_bad= s[1]==s[1] and (s[1]==-inf or (abs(s[1])<inf and F(s[1])<ex)); wrong+=lo_bad or hi_bad
        k=m(s); mbad+= k==k and k<inf and F(k)<abs(ex)
print('operations',N,'with a NaN end',nans,'false enclosures',wrong,'false magnitudes m()',mbad)
