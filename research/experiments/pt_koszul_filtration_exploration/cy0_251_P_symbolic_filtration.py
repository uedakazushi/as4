"""Discover the P-family plane and opposite-kernel closures over QQ(i)(lambda,r)."""
import sys,json,sympy as s
sys.path.insert(0,'code')
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal
from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import quotient
from cy_four_simple_rank_two_exact import to_sympy
la,x,g,U,Km,A,B,C,J,D,R=setup();r=s.symbols('r');RR=R.subs(normal(la,r,x,g,1),simultaneous=True).applyfunc(s.cancel);K=GaussianField([la,r])
rr=[[K.from_sympy(RR[i,j]) for j in range(6)] for i in range(16)]
def expr(v):return s.factor(to_sympy(v.a,K.base.variables)+s.I*to_sympy(v.b,K.base.variables),extension=s.I)
def sym(m):return [[str(expr(v)) for v in row] for row in m]
def transpose(m):return [list(row) for row in zip(*m)]
def mul(a,b):return [[sum((a[i][k]*b[k][j] for k in range(len(b))),K.zero) for j in range(len(b[0]))] for i in range(len(a))]
def null(matrix):
 rows={i:{j:v for j,v in enumerate(row) if v} for i,row in enumerate(matrix)};co,free,piv=quotient(rows,len(matrix[0]),K)
 return [[co[j].get(i,K.zero) for i in range(len(free))] for j in range(len(matrix[0]))]
def canonical(rows):
 rows=[list(row) for row in rows];rank=0
 for col in range(4):
  indices=[i for i in range(rank,len(rows)) if rows[i][col]]
  if not indices:continue
  ii=indices[0];rows[ii],rows[rank]=rows[rank],rows[ii];pivot=rows[rank][col];rows[rank]=[v/pivot for v in rows[rank]]
  for i in range(len(rows)):
   if i!=rank and rows[i][col]:
    co=rows[i][col];rows[i]=[a-co*b for a,b in zip(rows[i],rows[rank])]
  rank+=1
  if rank==len(rows):break
 return rows[:rank]
def product(v):return [[sum((v[i]*rr[4*i+j][k] for i in range(4)),K.zero) for k in range(6)] for j in range(4)]
def colon(J,v):return canonical(transpose(null(transpose(mul(product(v),null([row for u in J for row in product(u)]))))))
axes=[[K.one if i==j else K.zero for j in range(4)] for i in range(4)]
AA=[axes[0],axes[1]];BB=[axes[2],axes[3]];CC=colon([axes[0]],axes[1]);DD=colon([axes[2]],axes[3]);planes=[AA,BB,CC,DD]
print('C',sym(CC),'D',sym(DD),flush=True)
assert colon([axes[1]],CC[0])==BB and colon([axes[3]],DD[0])==AA
report={'planes':[],'opposite':[],'colons':[]}
for index in range(20):
 if index>=len(planes):break
 plane=planes[index];q=null([row for u in plane for row in product(u)]);assert len(q[0])==1
 mat=[[sum((rr[4*i+j][k]*q[k][0] for k in range(6)),K.zero) for j in range(4)] for i in range(4)]
 opposite=canonical(transpose(null(mat)));assert len(opposite)==2
 if opposite not in planes:planes.append(opposite)
 target=planes.index(opposite);report['opposite'].append(target)
 report['planes'].append({'basis':sym(plane),'q_matrix':sym(mat)})
 print('OPPOSITE',index,target,'PLANE_COUNT',len(planes),flush=True)
 json.dump(report,open('work/251_P_symbolic_filtration.json','w'),indent=2)
else:raise AssertionError('closure exceeded20')
for index,plane in enumerate(planes):
 options=[]
 for j,u in enumerate(axes):
  if len(canonical([*plane,u]))!=2:continue
  v=next(row for row in plane if len(canonical([u,row]))==2);co=colon([u],v)
  if co in planes:options.append({'J_axis':j,'v':sym([v])[0],'K':planes.index(co)})
 assert options,(index,'no closed colon');report['colons'].append(options)
 print('COLON',index,options,flush=True)
json.dump(report,open('work/251_P_symbolic_filtration.json','w'),indent=2)
print('P_SYMBOLIC_PLANE_AND_OPPOSITE_CLOSURE_PASS',len(planes),flush=True)
