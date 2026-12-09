"""Exact squarefree-frame cyclic kernel and single-weight rigidity.

The manuscript supplies the structural rank and no-relation-path arguments;
these checks do not assume regularity from rank alone.
"""
import json
from itertools import combinations, permutations, product
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K,cyclic
from verify_scalar_quantum import parameters
ROOT=Path(__file__).resolve().parents[1]
pairs=list(combinations(range(4),2));ij=list(combinations(range(12),2))
Z=s.Matrix.hstack(*[tensor_quad(Y[j]*Y[k])for j,k in pairs],*[s.I*v for v in K])
cols=[s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j])for j,k in ij]
M=s.Matrix.hstack(*[cyclic(v,s.I)for v in cols])
R=M.applyfunc(lambda v:s.expand((v+v.xreplace({s.I:-s.I}))/2))
N=DomainMatrix.from_Matrix(R).convert_to(s.QQ).nullspace().to_Matrix()
free=list(DomainMatrix.from_Matrix(N).convert_to(s.QQ).rref()[1]);N=N[:,free].inv()*N
assert N.shape==(18,66)and(M*N.T).applyfunc(s.expand)==s.zeros(256,18)
weights=[]
for row in N.tolist():
 ws={tuple(sum(q==v for q in pairs[j%6]+pairs[k%6])for v in range(4))for coeff,(j,k)in zip(row,ij)if coeff}
 assert len(ws)==1;weights.append(ws.pop())
assert weights.count((1,1,1,1))==6 and len(set(weights))==13
z=s.symbols('z0:18');C=s.zeros(12)
for coeff,(j,k)in zip(N.T*s.Matrix(z),ij):C[j,k]=coeff;C[k,j]=-coeff
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
p=pf(list(range(6)));adj=s.zeros(6)
for j,k in combinations(range(6),2):adj[j,k]=(-1)**(j+k)*pf([l for l in range(6)if l not in[j,k]]);adj[k,j]=-adj[j,k]
assert(C[:6,:6]*adj-p*s.eye(6)).applyfunc(s.expand)==s.zeros(6)
B=C[:6,6:];E=(p*C[6:,6:]+B.T*adj*B).applyfunc(s.expand)
# A scalar cyclic nonzero coefficient yields incoming-product zero iff
# outgoing-product zero at every vertex. Enumerate all boundary orientations.
balanced=[];acyclic=[]
for states in product(range(3),repeat=6):
 edges=[(j,k)if state==1 else(k,j)for(j,k),state in zip(pairs,states)if state]
 if any(any(j==v for j,k in edges)!=any(k==v for j,k in edges)for v in range(4)):continue
 balanced.append(states)
 cyclic_graph=any(all((path[j],path[(j+1)%n])in edges for j in range(n))for n in[2,3,4]for path in permutations(range(4),n))
 if not cyclic_graph:acyclic.append(states)
assert acyclic==[(0,)*6]
# Quantum top in this exact physical frame.
a,b,c=s.symbols('a b c',nonzero=True);q=parameters(a,b,c,-s.I)
words=list(product(range(4),repeat=4));wi={w:j for j,w in enumerate(words)};w=s.zeros(256,1)
for sig in permutations(range(4)):
 w[wi[sig]]=s.prod(-q[sig[j],sig[i]]for i in range(4)for j in range(i+1,4)if sig[i]>sig[j])
rows=list(Z.T.rref()[1]);L=s.zeros(12,16);Zi=Z[rows,:].inv()
for jj,rr in enumerate(rows):L[:,rr]=Zi[:,jj]
CQ=(L*s.Matrix(16,16,list(w))*L.T).applyfunc(s.factor)
vals=[s.factor(CQ[j,k])for j,k in ij];sub={z[j]:vals[ff]for j,ff in enumerate(free)}
assert(C.subs(sub)-CQ).applyfunc(s.simplify)==s.zeros(12)
assert all(s.cancel(ee.subs(sub))==0 for ee in E)
t=s.Symbol('t');sub[z[0]]=t
expected=t*(-1+s.I)*(a-s.I*c)*(c-1)*(a*b+s.I)**2*(b*c-s.I)/2
assert s.cancel(E[0,1].subs(sub)-expected)==0
assert s.cancel(p.subs(sub)-sub[z[4]]*sub[z[8]]*sub[z[11]])==0
# Every repeated multidegree is in the same S4 orbit.
weight=(2,1,1,0)
assert set(permutations(weight))==set(weights)-{(1,1,1,1)}
# The entire single repeated-weight boundary, including non-quantum pure parts.
zero_repeat={z[j]:0 for j,wt in enumerate(weights)if wt!=(1,1,1,1)and j!=0};zero_repeat[z[0]]=1
ES=E.subs(zero_repeat)
qs=[s.cancel(-4*ES[0,5]/(z[11]*z[8])),s.cancel(-4*ES[1,4]/(z[11]*z[4])),s.cancel(-4*ES[2,3]/(z[4]*z[8])),s.cancel(-4*ES[0,1]/z[11])]
witness=json.loads((ROOT/'research_inputs/scalar_quarter_zero_commutator_single_weight_witness.json').read_text())
mult=[s.sympify(v,locals={str(zz):zz for zz in z})for v in witness['multipliers']]
assert s.expand(sum(g*q for g,q in zip(mult,qs))-(z[11]**2+4*z[14]**2)*z[4]*z[8]*z[11])==0
for sign in[1,-1]:
 ii=sign*s.I;ss={z[11]:-2*ii*z[14]};ps=[s.expand(q.subs(ss))for q in qs]
 u=z[4]-((1-ii)*z[8]+(2*ii-2)*z[10]-4*z[14])/2
 vv=z[5]-((ii-1)*z[8]+(2*ii-2)*z[10]-4*ii*z[14])/4
 assert s.expand(z[14]*u-(-ps[0]+ps[3])/4)==0
 assert s.expand(z[14]*vv-(-ps[0]+(1-ii)*ps[1]+ii*ps[3])/8)==0
 su=zero_repeat|{z[11]:-2*ii*z[14],z[5]:s.solve(vv,z[5])[0],z[4]:s.solve(u,z[4])[0]}
 cc=C.subs(su,simultaneous=True);Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.cancel)
 for col,coeff in[(0,-s.Rational(sign,2)),(1,s.Rational(sign,2)),(3,-s.Rational(sign,2))]:
  assert all(s.cancel(Th[row,col]-(coeff if row==col else 0))==0 for row in range(6))
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
 'scope':'Scalar Nakayama +/-i,c=0,four independent base points: tops with at most one repeated-letter multidegree, including all boundary multilinear components.',
 'cyclic_constraint_shape':list(M.shape),'kernel_dimension':18,'free':free,
 'kernel':[[str(v)for v in row]for row in N.tolist()],'weights':weights,
 'multilinear_dimension':6,'boundary_orientations_checked':729,'balanced_orientations':len(balanced),
 'balanced_acyclic_orientations':1,'quantum_coordinates':{str(k):str(v)for k,v in sub.items()},
 'single_weight_schur_identity':str(expected),'single_weight_boundary':'Delta*p ideal identity; two conjugate linear branches; actual directed triangle in both branches',
 'limitations':['The structural proof uses finite global dimension via the no-relation-path lemma.','Several repeated weights are not classified.','General zero-commutator base geometry and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
print('PASS: squarefree cyclic kernel18; multilinear rank splitting and 729 zero-boundary graphs; all single-weight boundaries excluded by actual directed triangles')
