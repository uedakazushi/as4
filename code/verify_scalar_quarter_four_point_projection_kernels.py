"""All marked four-independent-point projection charts and full quarter-turn cyclic kernels."""
from pathlib import Path
from itertools import combinations,permutations,product
import json,sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_four_point_projection_kernels'
a,b,c,d=Y;x,y=s.symbols('x y');EDGES=list(combinations(range(4),2));MON=[a*b,a*c,a*d,b*c,b*d,c*d]
CASES={'edge':[1,0,0,0,0,0],'adjacent':[1,1,0,0,0,0],'matching':[1,0,0,0,0,1],'triangle':[1,1,0,1,0,0],'star':[1,1,1,0,0,0],'path':[1,0,0,1,0,1],'cycle':[1,0,x,1,0,1],'paw':[1,1,1,1,0,0],'five':[1,1,1,1,x,0],'six':[1,1,1,1,x,y]}

def main():
 # Ten orbits exhaust all nonempty supports of the six-edge coefficient vector.
 def orbit(bits):
  out=set()
  for p in permutations(range(4)):
   target=[0]*6
   for val,(i,j)in zip(bits,EDGES):target[EDGES.index(tuple(sorted((p[i],p[j]))))]=val
   out.add(tuple(target))
  return out
 orbits=[orbit(tuple(int(v!=0)for v in hh))for hh in CASES.values()];assert len(set.union(*orbits))==63 and sum(map(len,orbits))==63
 ZZ=list(map(tensor_quad,MON))+K;pairs=list(combinations(range(12),2));basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i])for i,j in pairs]);cyc=s.Matrix.hstack(*[cyclic(basis[:,j],s.I)for j in range(66)]);ns=cyc.nullspace();N=s.Matrix.hstack(*ns);assert len(ns)==18 and (cyc*N).applyfunc(s.expand)==s.zeros(256,18)
 cc=s.symbols('c:18');B0=s.zeros(12)
 for val,(i,j)in zip(N*s.Matrix(cc),pairs):B0[i,j]=val;B0[j,i]=-val
 def exact_kernel(L):
  DM=DomainMatrix.from_Matrix(L).convert_to(s.QQ_I.frac_field(x,y));RR,piv=DM.rref();rows=DM.extract(range(12),piv).transpose().rref()[1];minor=s.factor(DM.domain.to_sympy(DM.extract(rows,piv).det()));rr=RR.to_Matrix();free=[j for j in range(18)if j not in piv];NK=s.zeros(18,len(free))
  for col,j in enumerate(free):
   NK[j,col]=1
   for row,i in enumerate(piv):NK[i,col]=-rr[row,j]
  assert (L*NK).applyfunc(s.cancel)==s.zeros(12,len(free))and NK[free,:]==s.eye(len(free))
  assert all(not s.denom(s.cancel(minor*v)).free_symbols for v in NK)
  return len(piv),minor,NK,rows,piv
 systems={};records=[]
 for name,hh in CASES.items():
  selected=[j for j,v in enumerate(hh)if v==1];weights=s.Matrix([[int(i in EDGES[j])for i in range(4)]for j in selected]);assert weights.rank()==len(selected)
  eq=s.Matrix([hh+[0]*6])*B0;L=s.Matrix(list(eq)).jacobian(cc);assert (L.T*s.Matrix(hh+[0]*6)).applyfunc(s.expand)==s.zeros(18,1)
  rank,minor,NK,rows,piv=exact_kernel(L);expected={'edge':6,'adjacent':8,'matching':11,'triangle':8,'star':8,'path':11,'cycle':11,'paw':11,'five':11,'six':11}[name];assert rank==expected
  tt=s.symbols('t:'+str(NK.cols));BB=B0.subs(dict(zip(cc,NK*s.Matrix(tt))),simultaneous=True);T=s.zeros(12,11)
  for j in range(11):T[j+1,j]=1
  for j in range(5):T[0,j]=-hh[j+1]
  reduced=BB[1:,1:];assert (BB-T*reduced*T.T).applyfunc(s.cancel)==s.zeros(12)
  if name=='cycle':assert s.expand(minor+65536*s.I*x*x*(2*x-1))==0
  if name=='five':assert s.expand(minor+65536*s.I*x*(x-2)*(x-1)**2)==0
  if name=='six':assert s.expand(minor-65536*s.I*y*(x-1)**2*(x+y-2))==0
  systems[name]=L;records.append({'case':name,'h':list(map(str,hh)),'support_orbit_size':len(orbits[list(CASES).index(name)]),'independent_normalized_weight_rows':weights.tolist(),'kernel_dimension':NK.cols,'rank_minor':str(minor),'pivot_rows':rows,'pivot_columns':piv,'small_system':[[str(v)for v in row]for row in L.tolist()],'kernel':[list(map(str,row))for row in NK.T.tolist()],'B':[[str(s.factor(v))for v in row]for row in reduced.tolist()]})
 boundary=[]
 for name,sub,expected in [('cycle',{x:s.Rational(1,2)},11),('five',{x:1},11),('five',{x:2},11),('six',{x:1},11),('six',{y:2-x},11),('six',{x:1,y:1},8)]:
  L=systems[name].subs(sub);rank,minor,NK,rows,piv=exact_kernel(L);assert rank==expected
  if name=='six'and sub=={x:1}:assert s.expand(minor+65536*s.I*y*(y-1)**3)==0
  if name=='six'and sub=={y:2-x}:assert s.expand(minor-196608*s.I*(x-2)*(x-1)**3)==0
  boundary.append({'case':name,'substitution':str(sub),'kernel_dimension':NK.cols,'rank_minor':str(minor),'pivot_rows':rows,'pivot_columns':piv,'kernel':[list(map(str,row))for row in NK.T.tolist()]})
 # The genuine full-support jump is precisely the fifth point (1:1:1:1) in this gauge.
 qs=[MON[j]-CASES['six'][j]*MON[0]for j in range(1,6)];assert [s.expand(q.subs(dict(zip(Y,[1]*4))))for q in qs]==[0,0,0,1-x,1-y]
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Necessary marked projection classification and full cyclic coefficient kernels for scalar +/-i c1 whose symmetric base locus contains four distinct projectively independent points.',
 'squarefree_full_cyclic_kernel_dimension':18,'squarefree_full_cyclic_kernel':[list(map(str,n))for n in ns],'all10_support_charts':records,'all_rank_minor_boundaries':boundary,
 'limitations':['These are marked projection/kernel normal forms, not regular algebra or isomorphism classifications.','No assertion that every c1 base locus contains four independent reduced points; degenerate spans and nonreduced schemes remain.','Coefficient rank6/regularity, c0, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=lambda z:int(z)if isinstance(z,s.Integer)else str(z))+'\n');print('PASS: all63 nonzero supports in10 orbits, independent weight normalizations, full18 cyclic system, all generic and exceptional kernel charts; only genuine full-support jump at x=y=1')
if __name__=='__main__':main()
