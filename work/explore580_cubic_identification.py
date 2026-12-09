exec(open('work/explore579_cubic_base.py').read().split('L=s.zeros')[0])
# Primary Theorem1.9 T31,with a=u*A,b=B in the candidate.
P=s.Matrix([[s.I,1],[s.I-1,1-s.I]]);T=s.zeros(8,2)
terms=[{(0,0,0):1,(0,0,1):1,(0,1,1):1,(1,1,1):1},{(0,0,0):-s.I,(1,0,0):-1,(1,1,0):s.I,(1,1,1):1}]
for j,t in enumerate(terms):
 for w,c in t.items():T[4*w[0]+2*w[1]+w[2],j]=c
PP=s.kronecker_product(P,P,P);TR=(PP*T).applyfunc(s.expand);cols=R.T.rref()[1];S=R[list(cols),:].inv()*TR[list(cols),:];assert s.simplify(R*S-TR)==s.zeros(8,2)and S.det()!=0;print('T31_MAP',P,'DET',P.det(),'RELATION_MATRIX',S,flush=True)
