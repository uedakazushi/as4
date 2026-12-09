import sys,json,sympy as s
from pathlib import Path
from itertools import product,combinations
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,WORDS,LOOKUP,LEFT
from exact_multivariate_hilbert import hilbert
D=reconstruct([Y[0]*Y[1],Y[0]*Y[2],Y[0]*Y[3],Y[1]**2,Y[2]**2,Y[3]**2]);z=s.Symbol('z');F={(1,2,3):1,(2,3,1):1,(3,1,2):1,(1,3,2):-1,(3,2,1):-1,(2,1,3):-1,(1,1,1):z,(2,2,2):z,(3,3,3):z};w=s.zeros(256,1)
for word,co in F.items():
 seed=(0,)+word
 for j in range(4):
  rotated=seed[-j:]+seed[:-j]if j else seed;w[LOOKUP[rotated]]+=(-s.I)**j*co
assert(w+s.I*w[LEFT,:]).applyfunc(s.expand)==s.zeros(256,1);W=s.Matrix(16,16,list(w));assert W.T==-W;Z=D['frame'];rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);C=(L*W*L.T).applyfunc(s.expand);assert(Z*C*Z.T-W).applyfunc(s.expand)==s.zeros(16);co=s.Matrix([C[a,b]for a,b in combinations(range(12),2)]);v=co[D['free_rows'],:];assert(D['kernel']*v-co).applyfunc(s.expand)==s.zeros(66,1);print('KERNEL_COORDS',[(j,s.factor(c))for j,c in enumerate(v)if c!=0],flush=True);print('SSDET',s.factor(C[:6,:6].det()),flush=True)
for q in(s.I,-s.I):
 R=s.zeros(16,6)
 for j,x in enumerate((1,2,3)):R[4*x,j]=1;R[x,j]=-q
 for j,(x,y,k)in enumerate(((1,2,3),(2,3,1),(3,1,2)),3):R[4*x+y,j]=1;R[4*y+x,j]=-1;R[5*k,j]=z
 print('Q',q,'relationsrank',R.rank(),'JOINRANK',s.Matrix.hstack(R,W).rank(),flush=True)
 if s.Matrix.hstack(R,W).rank()==6:
  rref=R.T.rref()[1];assert(W-R*R[list(rref),:].inv()*W[list(rref),:]).applyfunc(s.cancel)==s.zeros(16);rr=R.subs(z,1);K=s.QQ_I;rels=[[(a,b,K.from_sympy(rr[4*a+b,j]))for a,b in product(range(4),repeat=2)if rr[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,6);print('Z1_DIMS',dims,flush=True)
Path('work/1708_onepoint_Sklyanin_Ore_tensor_report.json').write_text(json.dumps({'tensor':'sum_j(-i)^j tau^j(aF3),F3=cyclic(bcd-bdc)+z(b^3+c^3+d^3)','coordinates':{str(j):str(c)for j,c in enumerate(v)if c!=0},'SSdet':str(s.factor(C[:6,:6].det()))},indent=2)+'\n')
