# Task 1: exact audit of E6+E6* p=5 data (vectors transcribed from the pasted Attain.lean)
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter
import sympy as sp
R=[]
for i,j in combinations(range(5),2):
    for s in (2,-2):
        v=[0]*6; v[i]=2; v[j]=s; R.append(tuple(v))
pasted_half="""1 1 1 1 1 1;1 1 1 -1 -1 1;1 1 -1 1 -1 1;1 1 -1 -1 1 1;1 -1 1 1 -1 1;1 -1 1 -1 1 1;1 -1 -1 1 1 1;1 -1 -1 -1 -1 1;-1 1 1 1 -1 1;-1 1 1 -1 1 1;-1 1 -1 1 1 1;-1 1 -1 -1 -1 1;-1 -1 1 1 1 1;-1 -1 1 -1 -1 1;-1 -1 -1 1 -1 1;-1 -1 -1 -1 1 1"""
R+= [tuple(map(int,x.split())) for x in pasted_half.split(';')]
D=[(0,0,0,0,0,4)]
for i in range(5):
    for s in (6,-6):
        v=[0]*6; v[i]=s; v[5]=-2; D.append(tuple(v))
pd="""3 3 3 3 -3 1;3 3 3 -3 3 1;3 3 -3 3 3 1;3 3 -3 -3 -3 1;3 -3 3 3 3 1;3 -3 3 -3 -3 1;3 -3 -3 3 -3 1;3 -3 -3 -3 3 1;-3 3 3 3 3 1;-3 3 3 -3 -3 1;-3 3 -3 3 -3 1;-3 3 -3 -3 3 1;-3 -3 3 3 -3 1;-3 -3 3 -3 3 1;-3 -3 -3 3 3 1;-3 -3 -3 -3 -3 1"""
D+=[tuple(map(int,x.split())) for x in pd.split(';')]
f=lambda v,w: sum(a*b for a,b in zip(v[:5],w[:5]))+3*v[5]*w[5]
assert len(R)==36 and len(D)==27 and all(f(v,v)==8 for v in R) and all(f(v,v)==48 for v in D)
print('rr per row',{tuple(sorted(Counter(abs(f(v,w)) for w in R).items())) for v in R})
print('dd per row',{tuple(sorted(Counter(abs(f(v,w)) for w in D).items())) for v in D})
print('rd per root row',{tuple(sorted(Counter(abs(f(v,w)) for w in D).items())) for v in R}, 'per dual row',{tuple(sorted(Counter(abs(f(v,w)) for w in R).items())) for v in D})
S=lambda X,Y:sum(abs(f(v,w))**5 for v in X for w in Y)
print('sums',S(R,R),S(R,D),S(D,D), (S(R,R),S(R,D),S(D,D))==(1916928,107495424,9137111040))
# root system closure check + rank + E6 vs others
allr=set(R)|{tuple(-x for x in v) for v in R}
refl=all(tuple(a-F(2*f(v,w),f(w,w))*b for a,b in zip(v,w)) in allr for v in allr for w in allr); print('72 roots closed under reflections',refl)
print('dual pairing integral: <root,dual>/ (normalised root^2=2)', {abs(f(v,w)) for v in R for w in D})
s6=sp.sqrt(6)
A=sp.Rational(1+0)*(1+20*sp.Rational(1,2)**5)/36; B=(1+16*sp.Rational(1,4)**5+10*sp.Rational(1,2)**5)/27
C=sp.Rational(4,9)*(sp.Rational(3,8))**sp.Rational(5,2)
A2=sp.Rational(S(R,R),36**2*8**5); B2=sp.Rational(S(D,D),27**2*48**5); C2=sp.Rational(S(R,D),36*27)/sp.sqrt(8*48)**5
print('A,B,C agree',sp.simplify(A-A2)==0,sp.simplify(B-B2)==0,sp.simplify(C-C2)==0,sp.nsimplify(C))
E=sp.radsimp(sp.simplify((A*B-C**2)/(A+B-2*C))); w=sp.radsimp(sp.simplify((B-C)/(A+B-2*C)))
bd=(7661+2538*s6)/326628
print('E=',E,' equals pasted bound:',sp.simplify(E-bd)==0, sp.N(E,30)); print('w_root=',w,sp.N(w,20),' per root line',sp.N(w/36,12),' per dual line',sp.N((1-w)/27,12))
lam1=sp.simplify(w*A+(1-w)*C-bd); lam2=sp.simplify(w*C+(1-w)*B-bd); print('stationarity residues',lam1,lam2)
# comparison
u=sp.gamma(3)*sp.gamma(3)/(sp.gamma(sp.Rational(1,2))*sp.gamma(sp.Rational(11,2)))
print('uniform',sp.N(u,12),'design weight 3/5',sp.N(sp.Rational(9,25)*A+sp.Rational(4,25)*B+sp.Rational(12,25)*C,18), 'E6 only',sp.N(A,12),'E6* only',sp.N(B,12))
