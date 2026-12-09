"""Lift the finite-field pattern to exact QQ(i)(lambda) bilinear identities."""
import sys,json,sympy as s
sys.path.insert(0,'code')
from sympy.polys.matrices import DomainMatrix
from exact_multivariate_hilbert import quotient
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction import normals
la,x,g,U,Km,A,B,C,J,D,R=setup();RR=R.subs(normals(la,x,g,1),simultaneous=True).applyfunc(s.cancel);K=s.QQ_I.frac_field(la)
rr=[[K.from_sympy(RR[i,j]) for j in range(6)] for i in range(16)]
def null(matrix):
 rows={i:{j:v for j,v in enumerate(row) if v} for i,row in enumerate(matrix)}
 co,free,piv=quotient(rows,len(matrix[0]),K)
 return [[co[j].get(i,K.zero) for i in range(len(free))] for j in range(len(matrix[0]))]
def mul(a,b):return [[sum((a[i][k]*b[k][j] for k in range(len(b))),K.zero) for j in range(len(b[0]))] for i in range(len(a))]
def transpose(a):return [list(row) for row in zip(*a)]
def sym(a):return s.Matrix([[K.to_sympy(v) for v in row] for row in a])
def product(v):return [[sum((v[i]*rr[4*i+j][k] for i in range(4)),K.zero) for k in range(6)] for j in range(4)]
axes=[[K.one if j==i else K.zero for j in range(4)] for i in range(4)]
def colon(J,v):
 rows=[row for u in J for row in product(u)];q=null(rows);return null(transpose(mul(product(v),q)))
def canonical(columns):return sym(transpose(columns)).rref()[0].applyfunc(s.factor)
ac=[axes[0],axes[2]];bd=[axes[1],axes[3]]
Ka=canonical(colon([axes[2]],axes[0]));Kb=canonical(colon([axes[3]],axes[1]));print('Kac',Ka,flush=True);print('Kbd',Kb,flush=True)
assert Ka.shape==Kb.shape==(2,4)
ka=[[K.from_sympy(v) for v in row] for row in Ka.tolist()];kb=[[K.from_sympy(v) for v in row] for row in Kb.tolist()]
back_a=canonical(colon([axes[0]],ka[1]));back_b=canonical(colon([axes[1]],kb[0]));print('BACK_A',back_a,'BACK_B',back_b,flush=True)
assert back_a==s.Matrix([[0,1,0,0],[0,0,0,1]]) and back_b==s.Matrix([[1,0,0,0],[0,0,1,0]])
report={'Kac':str(Ka),'Kbd':str(Kb)}
for tag,plane,partner in [('ac',ac,bd),('bd',bd,ac)]:
 q=null([row for u in plane for row in product(u)]);assert len(q[0])==1
 qmatrix=sym([[sum((rr[4*i+j][k]*q[k][0] for k in range(6)),K.zero) for j in range(4)] for i in range(4)]).applyfunc(s.factor)
 print('BILINEAR',tag,qmatrix,flush=True);assert qmatrix.rank()==2
 for u in partner:assert qmatrix*s.Matrix([K.to_sympy(v) for v in u])==s.zeros(4,1)
 report[tag]=str(qmatrix)
json.dump(report,open('work/250_T_symbolic_filtration.json','w'),indent=2);print('T_SYMBOLIC_FILTRATION_PATTERN_PASS',flush=True)
