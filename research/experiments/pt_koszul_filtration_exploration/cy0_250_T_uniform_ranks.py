import sys,json,itertools,sympy as s
sys.path.insert(0,'code')
from sympy.polys.matrices import DomainMatrix
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction import normals
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
la,x,g,U,Km,A,B,C,J,D,R=setup();RR=R.subs(normals(la,x,g,1),simultaneous=True).applyfunc(s.cancel)
allowed=[la,la+1,la+2,la+1-s.I,la+1+s.I,(la+1)**2+1]
axes=[s.eye(4)[i,:] for i in range(4)];wa=s.Matrix([[0,1,-s.I*la/(la+1-s.I),s.I*(la+1)*(la+1+s.I)/(la+1-s.I)]])
wb=s.Matrix([[1,0,-8/((la+1)**2+1),8*(la+1)/(la*(la+1+s.I))]])
ac=s.Matrix.vstack(axes[0],axes[2]);bd=s.Matrix.vstack(axes[1],axes[3]);Ka=s.Matrix.vstack(axes[0],wa);Kb=s.Matrix.vstack(wb,axes[1])
def product(v,left=True):
 return s.Matrix([[sum(v[i]*RR[(4*i+j if left else 4*j+i),k] for i in range(4)) for k in range(6)] for j in range(4)]).applyfunc(s.cancel)
def ideal2(W):return s.Matrix.vstack(*[product(W[i,:]) for i in range(W.rows)])
def universal_rank(M,rank,label):
 assert all(isunit(v.as_numer_denom()[1],allowed) for v in M)
 K=s.QQ_I.frac_field(la);dm=DomainMatrix.from_Matrix(M).convert_to(K);assert dm.rank()==rank
 common=None;used=[]
 for rows in itertools.combinations(range(M.rows),rank):
  for cols in itertools.combinations(range(M.cols),rank):
   v=dm.extract(rows,cols).det()
   if not v:continue
   n=s.cancel(K.to_sympy(v)).as_numer_denom()[0];pol=s.Poly(n,la,domain=s.QQ_I)
   common=pol if common is None else common.gcd(pol)
   used.append({'rows':rows,'columns':cols,'numerator':str(n)})
   if isunit(common.as_expr(),allowed):
    print('UNIFORM_RANK',label,rank,'MINORS',len(used),'GCD',s.factor(common.as_expr(),extension=s.I),flush=True)
    return {'rank':rank,'minor_numerators':used,'gcd':str(common.as_expr())}
 raise AssertionError((label,'uncovered exceptional rank drop',common))
report={}
for i,u in enumerate(axes):
 for left in [True,False]:report[str(i)+str(left)]=universal_rank(product(u,left),3,str(i)+str(left))
for label,W in [('ac',ac),('bd',bd),('Ka',Ka),('Kb',Kb)]:report[label]=universal_rank(ideal2(W),5,label)
for tag,Jv,v,KK in [('ac',axes[2],axes[0],Ka),('Ka',axes[0],wa,bd),('bd',axes[3],axes[1],Kb),('Kb',axes[1],wb,ac)]:
 extra=KK*product(v);combined=s.Matrix.vstack(product(Jv),extra)
 assert DomainMatrix.from_Matrix(combined).convert_to(s.QQ_I.frac_field(la)).rank()==3
 print('LINEAR_COLON',tag,'PASS',flush=True)
qac=s.Matrix([[0,0,0,0],[-4,0,la+1,0],[0,0,0,0],[4/(la+1),0,1,0]])
qbd=s.Matrix([[0,4,0,-4/(la+1)],[0,0,0,0],[0,la+1,0,1],[0,0,0,0]])
LU=(U.T*U).inv()*U.T
for tag,q in [('ac',qac),('bd',qbd)]:
 v=q.reshape(16,1);co=LU*v;assert (RR*co-v).applyfunc(s.cancel)==s.zeros(16,1)
 assert s.factor(q[[1,3],[0,2]].det())==-8 if tag=='ac' else s.factor(q[[0,2],[1,3]].det())==8
 print('RANK_TWO_RELATION',tag,'PASS',flush=True)
json.dump(report,open('work/250_T_uniform_ranks.json','w'),indent=2)
print('T_ALL_UNIVERSAL_BILINEAR_CHECKS_PASS',flush=True)
