"""Exclude all coefficients of the marked star symmetric projection for scalar +/-i."""
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache
import json
import sympy as s
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_star_support_exclusion'

def main():
 src=json.loads((ROOT/'certificates/scalar_quarter_four_point_projection_kernels_certificate.json').read_text());assert src['status']=='PASS';rec=next(r for r in src['all10_support_charts']if r['case']=='star');assert rec['kernel_dimension']==10
 t=s.symbols('t:10');u=s.symbols('u:10');B0=s.Matrix(rec['B']);D=s.diag(*([1]*5+[-s.I]*6));C0=D*B0*D;units=[]
 for v in t:
  co=[q for q in C0.diff(v)if q];unit=s.I if any(s.im(q)!=0 for q in co)else s.S.One;assert all(s.im(q/unit)==0 for q in co);units.append(unit)
 C0=C0.subs({v:v/uu for v,uu in zip(t,units)},simultaneous=True).applyfunc(s.expand);sspairs=list(combinations(range(5),2));Q=s.Matrix([C0[j,k]for j,k in sspairs]).jacobian(t);assert Q.det()!=0
 C=C0.subs(dict(zip(t,Q.inv()*s.Matrix(u))),simultaneous=True).applyfunc(s.expand);assert [C[j,k]for j,k in sspairs]==list(u)
 B=(D.inv()*C*D.inv()).applyfunc(s.expand);a,b,c,d=Y;quad=[a*c-a*b,a*d-a*b,b*c,b*d,c*d];Z=s.Matrix.hstack(*map(tensor_quad,quad),*K);w=s.Matrix(list(Z*B*Z.T));assert cyclic(w,s.I).applyfunc(s.expand)==s.zeros(256,1)
 rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 raw=[pf(ix)for ix in combinations(range(11),8)];assert all(raw)
 rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];hh=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero)for k in range(6)]
 def primitive(p):
  c,q=s.Poly(p.as_expr(),*u,domain=s.QQ).primitive();return c,rr.from_expr(q.as_expr())
 normalized=[primitive(p)for p in raw];hnormalized=[primitive(p)for p in hh];pp=[p for _,p in normalized];H=[p for _,p in hnormalized]
 proof=json.loads((ROOT/'research_inputs/scalar_quarter_star_support_witness.json').read_text());assert proof['variables']==list(map(str,u))and proof['pf_indices']==[list(ix)for ix in combinations(range(11),8)]
 assert proof['targets']==[{'cubic':0,'power':2},{'cubic':5,'power':3}];W=proof['witness'];assert len(W)==165 and all(len(row)==2 for row in W)
 for col,(j,n)in enumerate([(0,2),(5,3)]):
  coeff=[rr.from_expr(s.sympify(row[col]))for row in W];assert all(not q or all(sum(m)==3*n-4 for m in q)for q in coeff)
  assert sum((p*q for p,q in zip(pp,coeff)),rr.zero)==H[j]**n
  print('UNIVERSAL_POWER_IDENTITY_PASS',j,n,flush=True)
 edges=list(combinations(range(4),2));embedding=s.Matrix.vstack(s.Matrix([[-1,-1,0,0,0]]),s.eye(5));actions=[]
 for target in range(6):
  source=0 if target<3 else 5
  perm=next((0,)+p for p in permutations((1,2,3))if tuple(sorted((((0,)+p)[edges[target][0]],((0,)+p)[edges[target][1]])))==edges[source])
  PQ=s.zeros(6);PK=s.zeros(6)
  for j,(aa,bb)in enumerate(edges):
   k=edges.index(tuple(sorted((perm[aa],perm[bb]))));PQ[k,j]=1;PK[k,j]=1 if perm[aa]<perm[bb]else -1
  PS=(PQ*embedding)[1:,:];assert PQ*embedding==embedding*PS and PS.det()!=0
  P=s.diag(PS,PK);Cp=(P*C*P.T).applyfunc(s.expand);uu=[Cp[j,k]for j,k in sspairs]
  assert (C.subs(dict(zip(u,uu)),simultaneous=True)-Cp).applyfunc(s.expand)==s.zeros(11)
  hp=H[source].compose({v:rr.from_expr(q)for v,q in zip(rr.gens,uu)});mon=next(iter(H[target]));scalar=hp.get(mon,rr.domain.zero)/H[target][mon];assert scalar!=0 and hp==scalar*H[target]
  actions.append({'target_cubic':target,'source_cubic':source,'permutation':perm,'SS_substitution':list(map(str,uu)),'cubic_scalar':str(scalar)})
  print('CUBIC_ORBIT_PASS',target,flush=True)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All coefficients of the marked star projection h=(1,1,1,0,0,0) for scalar Nakayama +/-i and c=1 are excluded.','projection':list(map(str,quad)),'cyclic_kernel_dimension':10,'source_parameter_units':list(map(str,units)),'SS_coordinate_map_determinant':str(Q.det()),'C':C.tolist(),'B':B.tolist(),'SS_radical':list(map(lambda p:str(p.as_expr()),rad)),'six_cubics':list(map(lambda p:str(p.as_expr()),hh)),'primitive_cubics':list(map(lambda p:str(p.as_expr()),H)),'pf8_contents':list(map(lambda row:str(row[0]),normalized)),'cubic_contents':list(map(lambda row:str(row[0]),hnormalized)),'verified_power_identities':proof['targets'],'coordinate_permutation_actions':actions,'coefficient_ring':'QQ[u0,...,u9]; multipliers homogeneous of degrees2 and5; no localization or parameter exclusions','conclusion':'rank(C)<=6 implies all six radical-cross cubics vanish; SS rank4 then forces actual symmetric row rank<=4, contradicting c=1.','limitations':['Other marked supports, remaining six-edge parameters and base configurations remain open.','Independent audit, novelty search and global classification remain incomplete.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: full ten-coefficient star projection excluded by two power identities and S3 actions')
if __name__=='__main__':main()
