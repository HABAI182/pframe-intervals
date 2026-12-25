import mpmath as mp; mp.mp.dps=40; s5=mp.sqrt(5)
F={'E7':(4,lambda p:((1+32*2**-p)/63,(1+27*3**-p)/28,mp.mpf(3)/7*3**(-p/2))),'E6':(4,lambda p:((1+20*2**-p)/36,(1+16*4**-p+10*2**-p)/27,mp.mpf(4)/9*(mp.mpf(3)/8)**(p/2))),'R3':(6,lambda p:((1+5*5**(-p/2))/6,(1+6*3**-p+3*(s5/3)**p)/10,(((5+2*s5)/15)**(p/2)+((5-2*s5)/15)**(p/2))/2))}
w0={'E7':mp.mpf(8)/11,'E6':mp.mpf(3)/5,'R3':mp.mpf(5)/14}
for n,(a,f) in F.items():
    for e in ('1e-2','1e-6','1e-10'):
        e=mp.mpf(e); o=[]
        for p,s in ((a+e,e),(a+2-e,e)): A,B,C=f(p); w=(B-C)/(A+B-2*C); o.append((mp.nstr(w-w0[n],6),mp.nstr((w-w0[n])/s,8)))
        print(n,'distance',mp.nstr(e,2),'left end: delta, delta/q =',o[0],' right end: delta, delta/r =',o[1])
