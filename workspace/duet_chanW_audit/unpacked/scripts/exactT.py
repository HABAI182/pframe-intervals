"""facts T1-T5 and contact counts in exact arithmetic (Q(sqrt3), Q(sqrt6)) from an own enumeration on integer codes, replacing combi.py's 4-decimal rounding"""
import sys; sys.path.insert(0,'/home/user/w/run/src'); from fractions import Fraction as Fr; import pfcore as P
def run(cfg,d,nm):
    P.QS.d=d; IP,sz=cfg(); n=len(IP); key=lambda v:(v.a*abs(v.a)*1,v.b); S=set()
    L={}
    for r in IP:
        for v in r:
            sgn=(v.a>0)-(v.a<0) or (v.b>0)-(v.b<0); assert v.a==0 or v.b==0; L[v]=((abs(v.a),abs(v.b)),sgn)
    C=[[L[v] for v in r] for r in IP]
    for i in range(n):
        for j in range(i,n):
            for k in range(j,n):
                t=(C[i][j],C[i][k],C[j][k]); S.add((tuple(sorted(x[0] for x in t)),t[0][1]*t[1][1]*t[2][1]))
    return S
O=(Fr(1),Fr(0)); Z=(Fr(0),Fr(0)); h=(Fr(1,2),Fr(0)); q=(Fr(1,4),Fr(0)); t=(Fr(1,3),Fr(0))
E7=run(P.e7_config,3,'E7'); x=(Fr(0),Fr(1,3)); vals={v for T,_ in E7 for v in T}; print('E7 classes',len(E7),'values',sorted(map(str,vals)))
print('T1',not any(h in T and t in T for T,_ in E7),'T2',{T[0] if T[1:]==(t,t) else (T[2] if T[:2]==(t,t) else T[1]) for T,_ in E7 if T.count(t)>=2}=={O,t}|set(),'T3',{(T,s) for T,s in E7 if x in T and Z not in T and t not in T}=={(tuple(sorted((x,x,h))),1),(tuple(sorted((x,x,O))),1)})
E6=run(P.e6_config,6,'E6'); print('E6 classes',len(E6),'values',len({v for T,_ in E6 for v in T})); A={q,h,O}
def rest(T): L=list(T); L.remove(q); return L
print('T4',all((b in A)==(c in A) for T,_ in E6 if q in T for b,c in [rest(T)]),'T5',all(s==(-1)**T.count(h) for T,s in E6 if q in T and set(T)<={q,h}))
print('uneven triples with a 1/4 used in Step 3:',sorted((tuple(map(lambda v:str(v[0]) if v[1]==0 else 'x',T)),s) for T,s in E6 if q in T and Z not in T))
