import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
x=s.Symbol('x');src=json.load(open('work/284_six_line_family.json'));B=s.Matrix(src['B']);Z=s.Matrix(src['Z']);F=(Z*B*Z.T).applyfunc(s.cancel);field=s.QQ_I.frac_field(x)
def dm(M):return DomainMatrix.from_Matrix(M.applyfunc(s.cancel)).convert_to(field)
def linmul(v):return s.Matrix.vstack(*[sum((v[k]*F[4*j+k,:]for k in range(4)),s.zeros(1,16))for j in range(4)])
def colon(S,v):
 J=s.Matrix.vstack(*[linmul(S[row,:])for row in range(S.rows)])if S.rows else s.zeros(0,16);M=linmul(v).T.row_join(-J.T);N=dm(M).nullspace().to_Matrix().T[:4,:];R,piv=dm(N.T).rref();return R.to_Matrix()[:len(piv),:]
a,b,c,d=[s.eye(4)[i,:]for i in range(4)];u=s.Matrix([[1,0,1,x]]);v=s.Matrix([[0,1,1,1]]);out={}
for name,S,ell in [('C1',c,d),('C2',c.col_join(d),a),('ann_u',s.zeros(0,4),u),('ann_v',s.zeros(0,4),v),('C3',u,v)]:
 K=colon(S,ell);print(name,K.tolist(),flush=True);out[name]=K.tolist()
Path('work/284_six_symbolic_colons.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
