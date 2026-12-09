"""Exclude P2/P3 by universal rank defects and all four residual coefficient orbits."""
from pathlib import Path
from itertools import combinations,product
import json,sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
from verify_x_full22 import exact_hilbert_from_coefficients
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_line_one_products_excluded'

def main():
 rs=json.loads((ROOT/'certificates/scalar_quarter_line_one_projection_reduction_certificate.json').read_text())['all32_normalized_support_kernels'];tt=s.symbols('t:5');t0,t1,t2,t3,t4=tt;A,B,C,D,u,g=s.symbols('A B C D u g');reports=[]
 for name,key,G,E in [('P2',('product_align',[0,1,0]),s.Matrix([[A,0,0,0],[0,B,0,u],[0,0,C,g],[0,0,0,B*B/A]]),t0*t4-t1*t2-2*t2*t2),('P3',('product_other',[0,0]),s.Matrix([[A,0,0,0],[0,A,0,0],[0,0,C,g],[0,0,0,D]]),t0*t4+t1*t3)]:
  r=next(r for r in rs if(r['case'],r['support'])==key);BB=s.Matrix(r['B']);Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();cb=s.Matrix(list(BB)).jacobian(tt);ix=cb.T.rref()[1];BI=cb[list(ix),:].inv();P=s.kronecker_product(G,G)*Z;T=(ZI*P[list(rows),:]).applyfunc(s.cancel);assert (P-Z*T).applyfunc(s.cancel)==s.zeros(16,10)
  BN=(T*BB*T.T).applyfunc(s.cancel);new=(BI*s.Matrix(list(BN))[list(ix),:]).applyfunc(s.factor);assert (BN-BB.subs(dict(zip(tt,new)),simultaneous=True)).applyfunc(s.cancel)==s.zeros(10)
  pp8=[pf(BB.extract(I,I))for I in combinations(range(10),8)];gb=s.groebner([p for p in pp8 if p],*tt,extension=s.I);GE=s.groebner([E],*tt,extension=s.I);mm=[BB.extract(range(4),I).det()for I in combinations(range(10),4)];assert all(GE.reduce(s.expand(m))[1]==0 for m in mm)
  z=s.symbols('z');sat=s.groebner(list(gb)+[z*E-1],z,*tt,extension=s.I);constraints=[t1,t4]if name=='P2'else[t0+t1,t3+t4];assert all(sat.reduce(p)[1]==0 for p in constraints)
  x,y,h=s.symbols('x y h',nonzero=True);records=[]
  for epsilon in [0,1]:
   if name=='P2':
    sub={t0:x,t1:0,t2:y,t3:h if epsilon else 0,t4:0};tr={A:1,B:1,C:y/h if epsilon else 1,u:x/y,g:0};scale=y*y/h if epsilon else y;target=[0,0,1,epsilon,0]
   else:
    sub={t0:x,t1:-x,t2:h if epsilon else 0,t3:y,t4:-y};tr={A:1,C:x/h if epsilon else 1,D:x/y,g:0};scale=x*x/h if epsilon else x;target=[1,-1,epsilon,1,-1]
   assert (new.subs(sub,simultaneous=True).subs(tr,simultaneous=True)/scale-s.Matrix(target)).applyfunc(s.cancel)==s.zeros(5,1)
   F=(Z*BB.subs(dict(zip(tt,target)))*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*F.columnspace());assert R.cols==6 and BB.subs(dict(zip(tt,target)))[:4,:].rank()==4
   rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k]))for i,j in product(range(4),repeat=2)if R[4*i+j,k]]for k in range(6)];dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,3);expected=21 if name=='P3'and epsilon else 22
   assert dims==[1,4,10,expected];records.append({'parameters':target,'normalization':str(tr),'projective_scale':str(scale),'hilbert':dims,'exact_quotient':cert})
  reports.append({'case':name,'E':str(E),'pf8_groebner':list(map(str,gb)),'all210_symmetric4minors_divisible_by_E':True,'E_nonzero_saturation':list(map(str,sat)),'group_matrix':[[str(v)for v in row]for row in G.tolist()],'exact_coefficient_action':list(map(str,new)),'all_remaining_orbits':records})
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All P2/P3 coefficients excluded for scalar +/-i c2; only P1=(ab,ac,ad,bc) remains unclassified in c2.',
 'two_full_exclusions':reports,'limitations':['The seven-dimensional P1 coefficient kernel still needs full regularity and isomorphism classification.','c<=1, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: both universal symmetric rank defects, saturated complementary loci, exact invertible normalizations covering all four orbits, cubic dimensions22/22/22/21')
if __name__=='__main__':main()
