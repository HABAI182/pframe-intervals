# independent recount of the numbers printed in interval_cert_report.md, own code from raw coordinates
import numpy as np, itertools, sys
from fractions import Fraction as Fr
from math import comb
g=(1+5**.5)/2
def lines(V):
    out=[]
    for v in V:
        v=np.array(v,float); v/=np.linalg.norm(v)
        if not any(abs(abs(v@w)-1)<1e-9 for w in out): out.append(v)
    return np.array(out)
ico=lines([(0,1,s*g) for s in(1,-1)]+[(1,s*g,0) for s in(1,-1)]+[(s*g,0,1) for s in(1,-1)])
dod=lines(list(itertools.product((1,-1),repeat=3))+[(0,g,s/g) for s in(1,-1)]+[(g,s/g,0) for s in(1,-1)]+[(s/g,0,g) for s in(1,-1)])
E8=[]
for i in range(8):
    for j in range(i+1,8):
        for a in(1,-1):
            for b in(1,-1): v=[0]*8; v[i]=a; v[j]=b; E8.append(v)
E8+=[[x/2 for x in s] for s in itertools.product((1,-1),repeat=8) if np.prod(s)==1]; E8=np.array(E8,float)
r=E8[0]; Q=np.linalg.svd(r[None])[2][1:]; E7=lines([v@Q.T for v in E8 if abs(v@r)<1e-9]); E7s=lines([v@Q.T for v in E8 if abs(v@r-1)<1e-9])
def geg(e,m):  # Gegenbauer coefficients c_n of t^e on S^{m-1}, normalised P_n(1)=1, exact
    def P(n):
        p0,p1=[Fr(1)],[Fr(0),Fr(1)]
        if n==0: return p0
        for j in range(1,n):
            c=[Fr(0)]*(j+2)
            for i,x in enumerate(p1): c[i+1]+=Fr(2*j+m-2,j+m-2)*x
            for i,x in enumerate(p0): c[i]-=Fr(j,j+m-2)*x
            p0,p1=p1,c
        return p1
    res={}; t=[Fr(0)]*e+[Fr(1)]
    for n in range(e,-1,-1):
        p=P(n); c=t[n]/p[n]; res[n]=c
        for i,x in enumerate(p): t[i]-=c*x
    return {n:str(c) for n,c in res.items() if n%2==0}
def run(nm,m,a,O,K,N,pp):
    print('=====',nm); print('c_n(a)',geg(a,m)); print('c_n(a+2)',geg(a+2,m))
    X=np.vstack(O); n1,n2=map(len,O); G=np.round(X@X.T,12); W=lambda w:np.r_[np.full(n1,w/n1),np.full(n2,(1-w)/n2)]
    def ABC(p): H=abs(G)**p; return H[:n1,:n1].mean(),H[n1:,n1:].mean(),H[:n1,n1:].mean()
    ws=[(lambda A,B,C:(B-C)/(A+B-2*C))(*ABC(p)) for p in np.linspace(a+1e-6,a+2-1e-6,2001)]; print('w range %.5f %.5f'%(min(ws),max(ws)))
    # triple classes: canonical |sorted|, sign of the product
    cls={}
    for i in range(n1+n2):
        t=G[i][:,None]; tt=G[i][None,:]; 
        for j in range(n1+n2):
            for k in range(n1+n2):
                T=(G[i,j],G[i,k],G[j,k]); s=np.sign(np.round(T[0]*T[1]*T[2],9)); key=(tuple(sorted((round(abs(x),7) for x in T),reverse=True)),int(s)); cls.setdefault(key,{}).setdefault('o',{}); ty=(i>=n1); c=cls[key]['o']; c[(ty,i)]=c.get((ty,i),0)+1
    det=lambda u,v,w:1+2*u*v*w-u*u-v*v-w*w; kinds={'interior':0,'boundary':0,'corner':0}; per=0; 
    for (t,s),d in cls.items():
        D=det(t[0],t[1],t[2]*(s if s else 1)); kd='corner' if min(t)>1-1e-9 else 'boundary' if abs(D)<1e-6 else 'interior'; kinds[kd]+=1; per+=2 if s==0 else 1; d['kind']=kd
    print('classes',len(cls),kinds,'per sector',per)
    om=[]
    for ty,name in ((False,'orbit1'),(True,'orbit2')):
        o=[(k,[v for (q,i),v in d['o'].items() if q==ty][0]) for k,d in cls.items() if {q for (q,i) in d['o']}=={ty}]
        print(' classes seen only from',name,[(k[0],k[1],c,cls[k]['kind']) for k,c in o])
    # kernel functionals
    ns=[[n for n in range(k,N+1) if n%2==0] for k in range(K+1)]
    def b(k,u):  # orthogonal-ish basis Gegenbauer C_{n-k}^{(k+m/2-1)}, normalised
        lam=k+m/2-1; P=[np.ones_like(u),2*lam*u]
        for j in range(1,N-k+1): P.append((2*(j+lam)*u*P[j]-(j+2*lam-1)*P[j-1])/(j+1))
        return np.stack([P[n-k]/abs(P0(n-k,lam)) for n in ns[k]],-1)
    def P0(n,lam):
        c=1.
        for j in range(n): c*=(2*lam+j)/(j+1)
        return c**.5
    def R(u,v,t):
        A=t-u*v; B=(1-u*u)*(1-v*v); M=m-1; R_=[np.ones_like(A),A]
        for k in range(1,K): R_.append(((2*k+M-2)*A*R_[k]-k*B*R_[k-1])/(k+M-2))
        return R_
    iu=[np.triu_indices(len(x)) for x in ns]; off=np.cumsum([0]+[len(x[0]) for x in iu])
    w=ws[int((pp-a)/2*2000)]; Wt=W(w)
    # null space per block
    V=[];dims=[]
    for k in range(K+1):
        M=[]
        for z in (0,n1):
            u=G[z]
            for j in range(n1+n2): M.append((Wt*R(u,np.full_like(u,G[z,j]),G[:,j])[k])@b(k,u))
        U,S,Vt=np.linalg.svd(np.array(M)); rk=int((S>1e-9*max(S[0],1e-3)).sum()) if S[0]>1e-9 else 0; V.append(Vt[rk:].T); dims.append((len(ns[k]),rk))
    free=sum((d-r)*(d-r+1)//2 for d,r in dims); print('block (dim,null)',dims,'free parameters',free)
    Fo=np.cumsum([0]+[(d-r)*(d-r+1)//2 for d,r in dims])
    def row(T):
        T=np.array(T,dtype=float); out=np.zeros(Fo[-1])
        for i,j,l in((0,1,2),(1,2,0),(2,0,1)):
            Rk=R(T[i],T[j],T[l])
            for k in range(K+1):
                x=b(k,T[i])@V[k]; y=b(k,T[j])@V[k]; S=np.outer(x,y); S=S+S.T; S[np.diag_indices(len(S))]/=2; out[Fo[k]:Fo[k+1]]+=S[np.triu_indices(len(S))]*Rk[k]
        return out
    vals=[];gr=[];h=1e-5
    for (t,s),d in cls.items():
        T=np.array([t[0],t[1],t[2]*(s if s else 1)]); T=np.where(abs(T)<1e-6,0,T)
        # exact coordinates
        T=np.array([np.sign(x)*min((abs(y) for y in np.unique(G)),key=lambda y:abs(y-abs(x))) for x in T]); vals.append(row(T))
        if d['kind']=='corner': continue
        D=np.eye(3)
        if d['kind']=='boundary': n_=np.array([2*T[1]*T[2]-2*T[0],2*T[0]*T[2]-2*T[1],2*T[0]*T[1]-2*T[2]]); D=np.linalg.svd(n_[None])[2][1:]
        for e in D: gr.append((-row(T+2*h*e)+8*row(T+h*e)-8*row(T-h*e)+row(T-2*h*e))/(12*h))
    def rk(M,tol=1e-7): 
        M=np.array(M); nr=np.linalg.norm(M,axis=1); M=M[nr>1e-6]; M=M/np.linalg.norm(M,axis=1)[:,None]; s=np.linalg.svd(M,compute_uv=False); i=int((s>tol).sum()); return i,s[i-1],(s[i] if i<len(s) else 0)
    print('rank of values',rk(vals),' rank of values+tangential gradients',rk(np.vstack([vals,gr])))
if sys.argv[1]=='E7': run('E7',7,4,[E7,E7s],7,14,5.1)
else: run('R3',3,6,[ico,dod],8,18,7.1)
