import random,subprocess
from fractions import Fraction as F
from math import comb
import sys; NN=int(sys.argv[1]); random.seed(int(sys.argv[2])); inp=[]; ps=[]
for _ in range(NN):
    n=[random.randrange(3,8) for _ in range(3)]; c=[random.uniform(-1,1)*10**random.choice([-17,-18,-19]) if random.random()<.8 else 1e-1*random.uniform(-1,1) for _ in range(n[0]*n[1]*n[2])]; h=[(random.randrange(3),random.choice((1,-1))) for _ in range(random.randrange(1,12))]
    ps.append((n,c,h)); inp.append(' '.join(map(str,n))+' '+' '.join(map(repr,c))+' '+str(len(h))+' '+' '.join(f'{a} {s}' for a,s in h))
out=subprocess.run(['./tensor_tests','x'],input=str(len(ps))+'\n'+'\n'.join(inp),capture_output=True,text=True).stdout.split(); k=0; bad=vb=0; tot=0; tr=0
def shift(v,s): # exact p((x+s)/2)
    r=[F(0)]*len(v)
    for i,x in enumerate(v):
        for j in range(i+1): r[j]+=x*comb(i,j)*s**(i-j)/2**i
    return r
for n,c,h in ps:
    ex={(i,j,l):F(c[(i*n[1]+j)*n[2]+l]) for i in range(n[0]) for j in range(n[1]) for l in range(n[2])}
    for ax,s in h:
        new={}
        for key in {tuple(x for t,x in enumerate(q) if t!=ax) for q in ex}:
            mk=lambda i:tuple(key[:ax])+(i,)+tuple(key[ax:]); v=shift([ex[mk(i)] for i in range(n[ax])],s)
            for i,x in enumerate(v): new[mk(i)]=x
        ex=new
    m=[int(x) for x in out[k:k+3]]; rem=F(float(out[k+3])); k+=4; box={}
    for i in range(m[0]):
        for j in range(m[1]):
            for l in range(m[2]): box[i,j,l]=(F(float(out[k])),F(float(out[k+1]))); k+=2
    drop=F(0); tr+=m!=n
    for q,x in ex.items():
        if q in box: tot+=1; lo,hi=box[q]; bad+= not lo<=x<=hi; drop+=max(lo-x,x-hi,F(0))
        else: drop+=abs(x)
    vb+= drop>rem
print('half(): coefficients',tot,'| tensors with truncation',tr,'| stored coefficient misses the exact one (allowed if rem covers it):',bad,'| total miss larger than rem:',vb)
