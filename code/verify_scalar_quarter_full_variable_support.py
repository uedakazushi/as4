"""Universal exclusion of symmetric projections supported on at most three variables."""
from pathlib import Path
from itertools import combinations,product
import json,sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_full_variable_support';a,b,c,d=Y
U=[a*a,a*b,a*c,b*b,b*c,c*c];Z=s.Matrix.hstack(*map(tensor_quad,U),*K);assert Z.rank()==12;ij=list(combinations(range(12),2))
M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=M.nullspace();assert len(N)==18;assert len(DomainMatrix.from_Matrix(M).convert_to(s.QQ_I).rref()[1])==48
allowed=[j for j,word in enumerate(product(range(4),repeat=4))if 3 not in word];forbidden=[j for j in range(256)if j not in allowed];tops=[]
for v in N:
 B=s.zeros(12)
 for coef,(j,k)in zip(v,ij):B[j,k]=coef;B[k,j]=-coef
 w=s.Matrix(list(Z*B*Z.T)).applyfunc(s.expand);assert cyclic(w,s.I).applyfunc(s.expand)==s.zeros(256,1);assert w[forbidden,:]==s.zeros(len(forbidden),1);tops.append(w)
assert s.Matrix.hstack(*tops)[allowed,:].rank()==18
# The 18 surviving tensors exhaust the ternary i-cyclic eigenspace.
words=list(product(range(3),repeat=4));visited=set();primitive=0
for word in words:
 if word in visited:continue
 orb=set();v=word
 for k in range(4):orb.add(v);v=v[-1:]+v[:-1]
 visited|=orb
 if len(orb)==4:primitive+=1
assert len(visited)==81 and primitive==18
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Every four-generator AS-regular algebra with scalar Nakayama +/-i, for all commutator dimensions.','statement':'The symmetric projection U is not contained in Sym^2(W) for any proper subspace W of V.','universal_space':'Sym^2(<a,b,c>) direct sum Lambda^2(V), dimension12','full_cyclic_constraint_rank':48,'full_kernel_dimension':18,'conclusion':'Every allowed cyclic top is supported on <a,b,c>^tensor4; hence first flattening rank at most3, contradicting AS-regular top rank4.','hand_proof':'Move the fourth variable across three adjacent positions using antisymmetry; the factor -1 disagrees with cyclic eigenvalue +/-i.','limitations':['Does not prove that the saturated base ideal has no linear equations.','Finite-base geometry, remaining scalar/global classification, independent audit and novelty search remain open.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: full-variable symmetric support necessary in every scalar-quarter stratum')
