exec(open('work/explore544_quantum_planes.py').read().split('for I in [')[0])
I=(3,);cross=[k for k,(a,b)in enumerate(pairs)if(a in I)!=(b in I)];outside=[k for k in range(6)if k not in cross];sign=s.diag(*[1 if pairs[k][0]in I else-1 for k in cross]);A=sign*Th.extract(cross,cross);B=Th.extract(outside,cross);O=B.col_join(B*A).col_join(B*A*A);mod=8*u**4+1
for rs in combinations(range(9),3):
 d=s.cancel(O[list(rs),:].det());num,den=d.as_numer_denom();r=s.rem(num,mod,u)
 if r!=0:print('BOUNDARY_NO_EIGENVECTOR',rs,s.factor(r),flush=True);break
else:print('BOUNDARY_INVARIANT_KERNEL',flush=True)
