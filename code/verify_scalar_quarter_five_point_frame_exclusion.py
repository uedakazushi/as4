"""Exclude c=1 scalar quarter-turn symmetric bases containing a projective frame."""
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
import json
import sympy as s
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_five_point_frame_exclusion'

def main():
 src=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert src['status']=='PASS'
 N=s.Matrix(src['squarefree_full_cyclic_kernel']).T;assert N.shape==(66,18)
 c=s.symbols('c:18');z=s.symbols('z:10');pairs=list(combinations(range(12),2));B0=s.zeros(12)
 for val,(j,k)in zip(N*s.Matrix(c),pairs):B0[j,k]=val;B0[k,j]=-val
 L=s.Matrix(list(s.Matrix([[1]*6+[0]*6])*B0)).jacobian(c);NK=s.Matrix.hstack(*L.nullspace());assert L.rank()==8 and NK.cols==10
 G=B0.subs(dict(zip(c,NK*s.Matrix(z))),simultaneous=True)[1:,1:]
 sspairs=list(combinations(range(5),2));Q=s.Matrix([G[j,k]for j,k in sspairs]).jacobian(z);assert Q.det()!=0
 B=G.subs(dict(zip(z,Q.inv()*s.Matrix(z))),simultaneous=True).applyfunc(s.expand)
 assert [B[j,k]for j,k in sspairs]==list(z)
 a,b,cc,d=Y;quad=[a*cc-a*b,a*d-a*b,b*cc-a*b,b*d-a*b,cc*d-a*b]
 Z=s.Matrix.hstack(*map(tensor_quad,quad),*K);w=s.Matrix(list(Z*B*Z.T));assert cyclic(w,s.I).applyfunc(s.expand)==s.zeros(256,1)
 D=s.diag(*([1]*5+[-s.I]*6));C=(4*D*B*D).applyfunc(s.expand);rr,*_=ring(z,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 raw=[pf(ix)for ix in combinations(range(11),8)];assert all(raw)
 rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];hh=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero)for k in range(6)]
 def primitive(p):
  content,expr=s.Poly(p.as_expr(),*z,domain=s.QQ).primitive();return content,rr.from_expr(expr.as_expr())
 normalized=[primitive(p)for p in raw];hnormalized=[primitive(p)for p in hh];pol=[p for _,p in normalized];H=[p for _,p in hnormalized]
 proof=json.loads((ROOT/'research_inputs/scalar_quarter_five_point_frame_witness.json').read_text());assert proof['variables']==list(map(str,z)) and proof['pf_indices']==[list(ix)for ix in combinations(range(11),8)]
 W=proof['witness'];assert len(W)==165 and proof['cubic_index']==5
 coeff=[rr.from_expr(s.sympify(q))for q in W];assert all(not q or all(sum(m)==2 for m in q)for q in coeff)
 assert sum((p*q for p,q in zip(pol,coeff)),rr.zero)==H[5]*H[5]
 print('CUBIC_SQUARE_IDENTITY_PASS',5,flush=True)
 # The projective-frame projection is invariant under all coordinate permutations.
 # Verify a permutation carrying each commutator component to the certified one.
 edges=list(combinations(range(4),2));embedding=s.Matrix.vstack(-s.ones(1,5),s.eye(5));actions=[]
 for target in range(6):
  perm=next(p for p in permutations(range(4))if tuple(sorted((p[edges[target][0]],p[edges[target][1]])))==edges[5])
  PQ=s.zeros(6);PK=s.zeros(6)
  for j,(aa,bb)in enumerate(edges):
   k=edges.index(tuple(sorted((perm[aa],perm[bb]))));PQ[k,j]=1;PK[k,j]=1 if perm[aa]<perm[bb]else -1
  PS=(PQ*embedding)[1:,:];assert PQ*embedding==embedding*PS and PS.det()!=0
  P=s.diag(PS,PK);Bprime=(P*B*P.T).applyfunc(s.expand);zz=[Bprime[j,k]for j,k in sspairs];sub=dict(zip(z,zz))
  assert (B.subs(sub,simultaneous=True)-Bprime).applyfunc(s.expand)==s.zeros(11)
  hp=H[5].compose({v:rr.from_expr(q)for v,q in zip(rr.gens,zz)})
  mon=next(iter(H[target]));scalar=hp.get(mon,rr.domain.zero)/H[target][mon];assert scalar!=0 and hp==scalar*H[target]
  actions.append({'target_cubic':target,'permutation':perm,'SS_substitution':list(map(str,zz)),'cubic_scalar':str(scalar)})
  print('CUBIC_ORBIT_IDENTITY_PASS',target,flush=True)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'For scalar Nakayama +/-i and c=1, exclude every symmetric projection whose common base contains a projective frame of five points; equivalently the full ten-dimensional cyclic kernel at six-edge x=y=1.', 'projection':list(map(str,quad)),'cyclic_constraint_rank':8,'cyclic_kernel_dimension':10,'SS_coordinate_map_determinant':str(Q.det()),'B':B.tolist(),'C':C.tolist(),'SS_radical':list(map(lambda p:str(p.as_expr()),rad)),'six_cubics':list(map(lambda p:str(p.as_expr()),hh)),'pf8_contents':list(map(lambda row:str(row[0]),normalized)),'cubic_contents':list(map(lambda row:str(row[0]),hnormalized)),'verified_square_identity_index':5,'coordinate_permutation_actions':actions,'coefficient_ring':'QQ[z0,...,z9], homogeneous quadratic multipliers; no parameter divisions or localization','conclusion':'rank(C)<=6 implies all six radical-cross cubics vanish; SS rank4 then forces actual symmetric row rank<=4, contradicting c=1.', 'limitations':['Other six-edge parameters and the remaining marked supports are not classified here.','Five common points that do not form a projective frame are not all covered by this statement.','Independent audit, novelty search and global classification remain incomplete.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n')
 print('PASS: entire ten-coefficient five-point-frame locus excluded by one exact square identity and all six coordinate-permutation components')
if __name__=='__main__':main()
