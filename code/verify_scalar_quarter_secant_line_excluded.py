"""Exclude all c=2 scalar +/-i secant binary-pencil line projections."""
from pathlib import Path
from itertools import combinations
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_secant_line_excluded'
a,b,c,d=Y;z=s.symbols('z')
CASES={'zero':[a*a,b*b,a*c,a*d],'scalar':[a*a,b*b,(a+b)*c,(a+b)*d],'diagonal':[a*a,b*b,(a+b)*c,(a+z*b)*d],'jordan0':[a*a,b*b,a*c,a*d+b*c],'jordan1':[a*a,b*b,(a+b)*c,(a+b)*d+b*c],'singular':[a*a,b*b,a*c,b*d],'diagonal_zero':[a*a,b*b,(a+b)*c,a*d],'diagonal_minus':[a*a,b*b,(a+b)*c,(a-b)*d]}

def main():
 reports=[]
 for name,qs in CASES.items():
  ZZ=list(map(tensor_quad,qs))+K;pairs=list(combinations(range(10),2));basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i])for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I)for j in range(45)]);ns=M.nullspace();N=s.Matrix.hstack(*ns);dim={'zero':4,'scalar':4,'diagonal':2,'jordan0':3,'jordan1':2,'singular':2,'diagonal_zero':2,'diagonal_minus':3}[name]
  assert len(ns)==dim and (M*N).applyfunc(s.cancel)==s.zeros(256,dim)
  tt=s.symbols('t:'+str(dim));co=N*s.Matrix(tt);B=s.zeros(10)
  for v,(i,j)in zip(co,pairs):B[i,j]=v;B[j,i]=-v
  rec={'case':name,'quadrics':list(map(str,qs)),'kernel_dimension':dim,'kernel':[list(map(str,n))for n in ns],'B':[[str(v)for v in row]for row in B.tolist()]}
  if name=='diagonal':
   piv=M.rref()[1];rows=M[:,piv].T.rref()[1];minor=s.factor(M.extract(rows,piv).det());assert s.expand(minor-32*s.I*z*z*(z-1)**2*(z+1))==0
   assert len(piv)==43 and N.rank()==2
   # Kernel denominators are only powers of z; the nonzero minor exhausts all possible jumps.
   den=s.lcm([s.denom(s.cancel(v))for v in N]);assert s.cancel(den/z**2)==1
   rec.update(rank43_minor=str(minor),pivot_rows=rows,pivot_columns=piv,kernel_denominator=str(den),exceptional_parameter_values=[0,1,-1])
  if name in ['zero','jordan0']:
   assert B[1,:]==s.zeros(1,10);rec['obstruction']='b² symmetric row identically zero'
  elif name in ['scalar','diagonal_minus']:
   assert (B[0,:]+B[1,:]).applyfunc(s.expand)==s.zeros(1,10);rec['obstruction']='a² and b² symmetric rows sum identically to zero'
  else:
   pp=[pf(B.extract(I,I))for I in combinations(range(1,10),6)];assert all(s.cancel(v)==0 for v in pp);rec['obstruction']='all84 six-Pfaffians off a² vanish identically; rank6 would put a² in R'
  reports.append(rec)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All scalar +/-i c2 line projections whose binary quadratic intersection is a secant pencil excluded, including every continuous pencil parameter and all kernel jumps.',
 'all_projection_cases_and_specializations':reports,
 'consequence':'With the tangent-pencil theorem, every intersection-dimension2 target is exactly P or J for each sign.',
 'limitations':['Intersection dimension1, c<=1, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: complete secant pencil normal forms, exact generic rank minor and all three specializations; universal symmetric rank or square obstruction in every case')
if __name__=='__main__':main()
