# E7: free-parameter count and equation ranks with and without the two extra functions |u|^3,|u|^5 per block; ranks across p (ends included)
import numpy as np
src=open('t3.py').read().split("if sys.argv[1]")[0]; exec(src)
def study(nm,m,a,O,K,N,Xs,ps):
    X=np.vstack(O); n1,n2=map(len,O); G=np.round(X@X.T,12); n=n1+n2; U=np.unique(np.round(abs(G),9)); ex=[abs(G).ravel()[np.argmin(abs(abs(G).ravel()-u))] for u in U]
    code=np.array([np.argmin(abs(np.array(ex)-abs(x))) for x in G.ravel()]).reshape(n,n); sg=np.sign(np.round(G,9)).astype(int)
    keys=set()
    for i in (0,n1):   # one pole per orbit is enough: every class has a member in orbit 1 or 2 and orbits are transitive
        A=np.stack([np.repeat(code[i][:,None],n,1),np.repeat(code[i][None],n,0),code],-1).reshape(-1,3); s=(sg[i][:,None]*sg[i][None]*sg).ravel(); A=np.sort(A,1)[:,::-1]; keys|=set(map(tuple,np.unique(np.c_[A,s],axis=0)))
    T0=[(np.array([ex[k[0]],ex[k[1]],ex[k[2]]*(k[3] if k[3] else 1)]),k[3]) for k in keys]
    print('=====',nm,'classes',len(T0))
    for Xt in Xs:
        ns=[[q for q in range(k,N+1) if q%2==0]+[1000+j for j in range(Xt)] for k in range(K+1)]
        def nrm(j,lam):
            c=1.
            for i in range(j): c*=(2*lam+i)/(i+1)
            return c**.5
        def b(k,u):
            lam=k+m/2-1; P=[np.ones_like(u),2*lam*u]
            for j in range(1,N-k+1): P.append((2*(j+lam)*u*P[j]-(j+2*lam-1)*P[j-1])/(j+1))
            o=[P[q-k]/nrm(q-k,lam) if q<1000 else abs(u)**(3+2*(q-1000))*(np.sign(u)*abs(u) if k%2 else 1) for q in ns[k]]; return np.stack(o,-1)
        def R(u,v,t):
            A=t-u*v; B=(1-u*u)*(1-v*v); M=m-1; R_=[np.ones_like(A),A]
            for k in range(1,K): R_.append(((2*k+M-2)*A*R_[k]-k*B*R_[k-1])/(k+M-2))
            return R_
        for p in ps:
            def ABC(p): H=abs(G)**p; return H[:n1,:n1].mean(),H[n1:,n1:].mean(),H[:n1,n1:].mean()
            pp=min(max(p,a+1e-6),a+2-1e-6); A_,B_,C_=ABC(pp); w=(B_-C_)/(A_+B_-2*C_); Wt=np.r_[np.full(n1,w/n1),np.full(n2,(1-w)/n2)]; V=[];dims=[]
            for k in range(K+1):
                M=np.vstack([(Wt[:,None]*R(G[z][:,None],G[z][None],G)[k]).T@b(k,G[z]) for z in (0,n1)]); S,Vt=np.linalg.svd(M)[1:]; rk=int((S>1e-9).sum()); V.append(Vt[rk:].T); dims.append((len(ns[k]),rk))
            Fo=np.cumsum([0]+[(d-r)*(d-r+1)//2 for d,r in dims])
            def rows(T):
                T=np.atleast_2d(T); out=np.zeros((len(T),Fo[-1]))
                for i,j,l in((0,1,2),(1,2,0),(2,0,1)):
                    Rk=R(T[:,i],T[:,j],T[:,l])
                    for k in range(K+1):
                        x=b(k,T[:,i])@V[k]; y=b(k,T[:,j])@V[k]; S=x[:,:,None]*y[:,None]; S=S+S.transpose(0,2,1); d=S.shape[1]; S[:,range(d),range(d)]/=2; iu=np.triu_indices(d); out[:,Fo[k]:Fo[k+1]]+=S[:,iu[0],iu[1]]*Rk[k][:,None]
                return out
            vals=rows(np.array([t for t,_ in T0])); gr=[]; h=2e-4
            for t,s in T0:
                if min(abs(t))>1-1e-9: continue
                D=np.eye(3); d=1+2*np.prod(t)-t@t
                if abs(d)<1e-9: v=np.array([t[1]*t[2]-t[0],t[0]*t[2]-t[1],t[0]*t[1]-t[2]]); D=np.linalg.svd(v[None])[2][1:]
                for e in D:
                    # gradients at a zero coordinate vanish for the extra functions; use a high-order formula elsewhere
                    f=lambda c:rows(t+c*h*e)[0]; gr.append((45*(f(1)-f(-1))-9*(f(2)-f(-2))+(f(3)-f(-3)))/(60*h))
            def rk(M):
                M=M[np.linalg.norm(M,axis=1)>1e-5]; M=M/np.linalg.norm(M,axis=1)[:,None]; s=np.linalg.svd(M,compute_uv=False); i=int((s>1e-7).sum()); return i,'gap %.0e/%.0e'%(s[i-1],s[i])
            print(f'extra functions {Xt} p={p}: null vectors per block',[d[1] for d in dims],'free',Fo[-1],'| rank values',rk(vals),'values+gradients',rk(np.vstack([vals,gr])),flush=True)
study('E7',7,4,[E7,E7s],7,14,[0,2],[4,4.7,5.3,6])
study('R3',3,6,[ico,dod],8,18,[0],[6,6.7,7.4,8])
