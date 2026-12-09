from pathlib import Path
import json,time,itertools,sys
from functools import lru_cache
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
start=time.monotonic();z=s.Symbol('z');f=s.Poly(5*z**4-2*z**3-2*z*z-2*z+2,z,domain=s.QQ);assert f.is_irreducible;K=s.QQ.algebraic_field((f,z));q=K.unit;p=-(q-1)*(q-2)/(2*q-1);vec=[1-p,p+2*q-2,p+q-1,1-p-q,p/2,K.one,p+q,p+2*q,p,q,K.one,K.zero]
x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];ch=next(c for c in json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text())['charts']if c['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(t):t for t in params}).subs({u:1,w:0})for c in row]for row in ch['polynomial_kernel']]);N0=N.subs({x:1,y:1});DX=N.diff(x).subs({x:1,y:1});DY=N.diff(y).subs({x:1,y:1});C=[[K.zero for j in range(12)]for i in range(12)]
for row,(i,j)in zip(N0.tolist(),PAIRS):co=sum((K.from_sympy(c)*v for c,v in zip(row,vec)),K.zero);C[i][j]=co;C[j][i]=-co
@lru_cache(None)
def pf(ix):
 if not ix:return K.one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
indices=list(range(10))+[11];directions=[]
for j in indices:directions.append([K.from_sympy(c)for c in N0[:,j]])
for D in [DX,DY]:directions.append([sum((K.from_sympy(c)*v for c,v in zip(row,vec)),K.zero)for row in D.tolist()])
dm=[]
for values in directions:
 dc=[[K.zero for j in range(12)]for i in range(12)]
 for co,(i,j)in zip(values,PAIRS):dc[i][j]=co;dc[j][i]=-co
 dm.append(dc)
rows=[]
for i,j in itertools.combinations(range(6,12),2):
 ix=tuple(range(6))+(i,j);assert not pf(ix);row=[]
 for dc in dm:row.append(sum(((-1)**(a+b+1)*dc[ix[a]][ix[b]]*pf(tuple(ix[k]for k in range(8)if k not in[a,b]))for a,b in itertools.combinations(range(8),2)),K.zero))
 rows.append(row)
J=DM(rows,(15,13),K);rel=J.extract(range(15),range(11));zero=J.extract(range(15),range(10));print('EXACT_WEAK_CANDIDATE_TANGENT_RANKS','relfull',rel.rank(),'relzero',zero.rank(),'totalfull',J.rank(),'totalzero',J.extract(range(15),list(range(10))+[11,12]).rank(),flush=True)
T,piv=rel.transpose().rref();rr=list(piv);assert len(rr)==11;dv=-(rel.extract(rr,range(11)).inv()*J.extract(rr,[11,12]));assert(rel*dv+J.extract(range(15),[11,12])).is_zero_matrix;d= dv.to_list();out={'status':'EXACT_WEAK_POINT_HAS_ALL_BASE_FIRST_ORDER_LIFTS','relative_full_rank':rel.rank(),'relative_zero_rank':zero.rank(),'total_full_rank':J.rank(),'u11_derivative_x':list(map(str,d[10][0].to_list())),'u11_derivative_y':list(map(str,d[10][1].to_list())),'u11_dx_nonzero':bool(d[10][0]),'u11_dy_nonzero':bool(d[10][1]),'L9_at_weak_point':list(map(str,(2*q-2).to_list())),'seconds':time.monotonic()-start};Path('work/2814_weak_candidate_tangent.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
