"""Exclude both square-containing candidates in the line intersection dimension1 stratum."""
from pathlib import Path
from itertools import combinations,product
import json,sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf
from verify_x_full22 import exact_hilbert_from_coefficients
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_line_one_squares_excluded'

def main():
 src=json.loads((ROOT/'certificates/scalar_quarter_line_one_projection_reduction_certificate.json').read_text())['all32_normalized_support_kernels'];tt=s.symbols('t:5');t0,t1,t2,t3,t4=tt;z=s.symbols('z');reports=[]
 for name,key in [('S1',('square_align',[0,1,0])),('S2',('square_other',[0,0]))]:
  rec=next(r for r in src if(r['case'],r['support'])==key);B=s.Matrix(rec['B']);E=t0*t4+s.I*t1*t2 if name=='S1'else t0*t4-s.I*t1*t3
  pp8=[pf(B.extract(J,J))for J in combinations(range(10),8)];gb=s.groebner([p for p in pp8 if p],*tt,extension=s.I);GE=s.groebner([E],*tt,extension=s.I)
  mm=[B.extract(range(4),J).det()for J in combinations(range(10),4)];assert all(GE.reduce(s.expand(m))[1]==0 for m in mm)
  record={'case':name,'rank_defect_polynomial':str(E),'pf8_groebner':list(map(str,gb)),'all210_symmetric4minors_divisible_by_E':True}
  if name=='S1':
   assert gb.reduce(s.expand(E**3))[1]==0;record['E_cubed_in_pf8_ideal']=True
  else:
   sat=s.groebner(list(gb)+[z*E-1],z,*tt,extension=s.I);assert sat.reduce(t1)[1]==0 and sat.reduce(t3)[1]==0
   record['E_nonzero_forces_t1_t3_zero']=True
   # Full U-stabilizer, proved geometrically in the manuscript; verify its complete action.
   A,Bb,C,D,g=s.symbols('A B C D g');G=s.Matrix([[A,0,0,0],[0,Bb,0,0],[0,0,C,g],[0,0,0,D]]);Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,rec['quadrics'])),*K);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();P=s.kronecker_product(G,G)*Z;T=ZI*P[list(rows),:];assert (P-Z*T).applyfunc(s.expand)==s.zeros(16,10)
   new=[A**3*C*t0,A*A*Bb*C*t1,A*Bb*C*(C*t2+g*t3),A*Bb*C*D*t3,Bb*Bb*C*D*t4];assert (T*B*T.T-B.subs(dict(zip(tt,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(10)
   record['full_group_action']=list(map(str,new))
   # On t1=t3=0 and t0*t4!=0, explicit normalizations cover t2=0/nonzero.
   for nonzero in [False,True]:
    par={t1:0,t3:0}
    if not nonzero:par[t2]=0
    transform={A:1,Bb:1,C:t0/t2 if nonzero else 1,D:t0/t4,g:0};scale=t0*t0/t2 if nonzero else t0
    coords=s.Matrix(new).subs(par).subs(transform,simultaneous=True)/scale;target=s.Matrix([1,0,int(nonzero),0,1]);assert (coords-target).applyfunc(s.cancel)==s.zeros(5,1)
   points=[]
   for p,expected in [([1,0,0,0,1],24),([1,0,1,0,1],22)]:
    FF=(Z*B.subs(dict(zip(tt,p)))*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*FF.columnspace());assert R.cols==6 and B.subs(dict(zip(tt,p)))[:4,:].rank()==4
    rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k]))for i,j in product(range(4),repeat=2)if R[4*i+j,k]]for k in range(6)];dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,3);assert dims==[1,4,10,expected];points.append({'parameters':p,'hilbert':dims,'exact_quotient':cert})
   record['all_remaining_orbits']=points
  reports.append(record)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Both S1/S2 projection candidates in scalar +/-i c2 line intersection dimension1 excluded at every coefficient.',
 'two_universal_exclusions':reports,'remaining_candidates':['P1=(ab,ac,ad,bc)','P2=(ab,ac,ad+b²,bc)','P3=(ab,ac,bc,(a-b)d)'],
 'limitations':['All three remaining product-type coefficient kernels require regularity and algebra-orbit classification.','c<=1, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all S1/S2 symmetric minors, cubic radical membership/saturation, full remaining stabilizer and all coefficient orbits, exact cubic dimensions24/22; both projections excluded')
if __name__=='__main__':main()
