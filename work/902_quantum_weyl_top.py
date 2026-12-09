import sys,json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
p,q=s.symbols('p q',nonzero=True);lam=int(sys.argv[1]);r=-1/q
if lam==2:q=1/p;r=-p
A=s.I/(p*q);B=-s.I*p*q;C=-s.I
rels=[{(1,0):1,(0,1):-p,(3,3):-1},{(2,0):1,(0,2):-q,(3,3):-(lam==2)},{(2,1):1,(1,2):-r},{(3,0):1,(0,3):-A},{(3,1):1,(1,3):-B},{(3,2):1,(2,3):-C}];R=s.zeros(16,6)
for j,rr in enumerate(rels):
 for(a,b),co in rr.items():R[4*a+b,j]=co
pairs=list(combinations(range(6),2));words=list(product(range(4),repeat=4));Ts=[]
for a,b in pairs:
 W=R[:,a]*R[:,b].T-R[:,b]*R[:,a].T;Ts.append([s.cancel(W[4*w[0]+w[1],4*w[2]+w[3]]+s.I*W[4*w[1]+w[2],4*w[3]+w[0]])for w in words])
M=s.Matrix.hstack(*[s.Matrix(col)for col in Ts]);params=[p]if lam==2 else[p,q];K=s.QQ_I.frac_field(*params);N=DomainMatrix.from_Matrix(M).convert_to(K).nullspace().to_Matrix();print('TOP_KERNEL_DIM',N.rows,flush=True);assert N.rows==1;coords=N[0,:];nonzero=next(co for co in coords if co!=0);coords=[s.cancel(co/nonzero)for co in coords];S=s.zeros(6)
for(a,b),co in zip(pairs,coords):S[a,b]=co;S[b,a]=-co
assert(M*s.Matrix(coords)).applyfunc(s.cancel)==s.zeros(256,1);print('TOP_SKEW',[(pair,str(co))for pair,co in zip(pairs,coords)if co!=0],flush=True);print('TOP_DET',s.factor(S.det()),flush=True);W=(R*S*R.T).applyfunc(s.cancel);cols=[(1,2,3),(0,2,3),(0,1,3),(0,1,2)];L=s.Matrix([[W[4*a+ww[0],4*ww[1]+ww[2]]for ww in cols]for a in range(4)]);print('LEFT_MINOR',s.factor(L.det()),flush=True);Path('work/902_quantum_weyl_lambda'+str(lam)+'_report.json').write_text(json.dumps({'scope':'Uniform scalar-quarter quantumWeyl sufficient family;not completeclassification.','lambda_support':lam,'coordinates':{str(pair):str(co)for pair,co in zip(pairs,coords)if co!=0},'middle_det':str(s.factor(S.det())),'left_minor':str(s.factor(L.det()))},indent=2)+'\n')
