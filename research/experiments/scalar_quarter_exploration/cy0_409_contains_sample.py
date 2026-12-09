import sys,json,sympy as s
from pathlib import Path
from itertools import product
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code');from scalar_quarter_reduced_point_normal_core import *
co=s.symbols('z0:19');rec=json.load(open('work/406_reduced_low_core.json'))['families'][1];part=s.Matrix(rec['part']);N=s.Matrix(rec['N']);ch={co[12]:0,co[14]:0,co[15]:0,co[17]:0,co[18]:0,co[16]:0};point=dict.fromkeys(co,0);point[co[1]]=1024*(1-s.I);sol=(part+N.T*s.Matrix(co)).subs(ch,simultaneous=True).subs(point).applyfunc(s.expand);data=json.load(open('work/406_contains_affine_high.json'));zeroF={s.Symbol('F'+str(j)):0 for j in range(18)};sub={**point,**zeroF};compat=[s.expand(s.sympify(v).subs(sub,simultaneous=True))for v in data['compatibility']];assert not any(compat);F=[s.expand(s.sympify(v).subs(sub,simultaneous=True))for v in data['F']];gf=[s.expand(s.sympify(data[n]).subs(point))for n in ['G1','G2']];U=[b*a+sum(v*m for v,m in zip(F[:6],MON)),b*c+sum(v*m for v,m in zip(F[6:12],MON)),b*d+sum(v*m for v,m in zip(F[12:18],MON))]+gf;print('U',U,flush=True);C=coefficient_matrix(list(sol[12:24]),list(sol[24:]));C[0,10]=C[10,0]=0;C[0,6]=1;C[6,0]=-1;assert C.rank()==6;Z=s.Matrix.hstack(*map(tensor_quad,U),*K);R=Z*C;cols=list(DomainMatrix.from_Matrix(R).convert_to(s.QQ_I).rref()[1]);R=R[:,cols];print('RELATIONS',R.T.rref()[0],flush=True)
rows=[]
for j in range(6):
 for e in range(4):
  v=s.Matrix(4,1,[int(k==e)for k in range(4)]);rows.extend([s.kronecker_product(v,R[:,j]),s.kronecker_product(R[:,j],v)])
rr=DomainMatrix.from_Matrix(s.Matrix.hstack(*rows)).convert_to(s.QQ_I).rank();print('A3',64-rr,flush=True)
print('LOCAL_GB',s.groebner([q.subs(b,1)for q in U],a,c,d).polys,flush=True);print('INFINITY_GB',s.groebner([q.subs(b,0)for q in U],a,c,d).polys,flush=True)
Path('work/409_contains_sample.json').write_text(json.dumps({'U':list(map(str,U)),'R':[[str(v)for v in row]for row in R.tolist()],'A3':64-rr},indent=2)+'\n')
