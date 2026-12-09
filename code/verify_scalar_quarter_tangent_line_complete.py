"""All c=2 scalar +/-i line projections with tangent binary-quadratic pencil."""
from pathlib import Path
from itertools import combinations,product
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf,pbw
from verify_x_full22 import exact_hilbert_from_coefficients
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_tangent_line_complete'
a,b,c,d=Y
CASES={'rank2_scalar':[a*a,a*b,b*c,b*d],'rank2_distinct':[a*a,a*b,b*c,(a+b)*d],'rank2_jordan':[a*a,a*b,b*c,a*c+b*d], 'rank1_align0':[a*a,a*b,b*c+a*d,a*c],'rank1_align1':[a*a,a*b,b*c+a*d,a*c+b*b],'rank1_cross0':[a*a,a*b,b*c,a*d],'rank1_cross1':[a*a,a*b,b*c,a*d+b*b],'rank0':[a*a,a*b,a*c+b*b,a*d]}

def main():
 reports=[];matrices={};tt7=s.symbols('t:7')
 for name,qs in CASES.items():
  ZZ=list(map(tensor_quad,qs))+K;pairs=list(combinations(range(10),2));bas=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i])for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(bas[:,j],s.I)for j in range(45)]);ns=M.nullspace();N=s.Matrix.hstack(*ns);dim=7 if name in ['rank2_scalar','rank1_align0','rank1_cross0','rank0']else 5
  assert len(ns)==dim and (M*N).applyfunc(s.expand)==s.zeros(256,dim)
  tt=s.symbols('t:'+str(dim));co=N*s.Matrix(tt);B=s.zeros(10)
  for v,(i,j)in zip(co,pairs):B[i,j]=v;B[j,i]=-v
  matrices[name]=B;pp8=[pf(B.extract(I,I))for I in combinations(range(10),8)];G8=s.groebner([p for p in pp8 if p],*tt,extension=s.I)
  rec={'case':name,'quadrics':list(map(str,qs)),'kernel_dimension':dim,'kernel':[list(map(str,n))for n in ns],'B':[[str(v)for v in row]for row in B.tolist()],'pf8_groebner':list(map(str,G8))}
  if name not in ['rank2_scalar','rank1_cross0']:
   p6=[pf(B.extract(I,I))for I in combinations(range(1,10),6)];assert all(G8.reduce(s.expand(p*p))[1]==0 for p in p6)
   rec['all84_complement_pf6_squares_in_pf8_ideal']=True
  elif name=='rank1_cross0':
   t0,t1,t2,t3,t4,t5,t6=tt;sub={t0:-s.I*t3*t4/t6,t1:0,t2:2*s.I*t4};BB=B.subs(sub)
   assert all(s.cancel(BB.extract(range(4),I).det())==0 for I in combinations(range(10),4))
   z=s.symbols('z');sat=s.groebner(list(G8)+[z*t6-1],z,*tt,extension=s.I)
   assert all(sat.reduce(p)[1]==0 for p in [t1,t2-2*s.I*t4,t0*t6+s.I*t3*t4])
   assert all(p.subs(t6,0)==0 for p in [pf(B.extract(I,I))for I in combinations(range(1,10),6)])
   rec['t6_nonzero_forces_symmetric_rank_at_most3']=True;rec['t6_zero_forces_square']=True
  reports.append(rec)
 B=matrices['rank2_scalar'];tt=tt7;t0,t1,t2,t3,t4,t5,t6=tt;Z=s.Matrix.hstack(*map(tensor_quad,CASES['rank2_scalar']),*K);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();cb=s.Matrix(list(B)).jacobian(tt);ix=cb.T.rref()[1];BI=cb[list(ix),:].inv()
 A,Bb,C,D,E,F,u,v=s.symbols('A B C D E F u v');G=s.Matrix([[A,0,u,v],[0,Bb,0,0],[0,0,C,D],[0,0,E,F]])
 P=s.kronecker_product(G,G)*Z;T=ZI*P[list(rows),:];assert (P-Z*T).applyfunc(s.expand)==s.zeros(16,10);BN=(T*B*T.T).applyfunc(s.expand);new=(BI*s.Matrix(list(BN))[list(ix),:]).applyfunc(s.factor)
 expected=[A*A*Bb*(A*t0-s.I*t1*u-s.I*t2*v),A*A*Bb*(C*t1+D*t2),A*A*Bb*(E*t1+F*t2),Bb*Bb*(A*C*t3+A*D*t4+C*t6*v-D*t6*u),Bb*Bb*(A*E*t3+A*F*t4+E*t6*v-F*t6*u),A*Bb*t5*(C*F-D*E),Bb*Bb*t6*(C*F-D*E)]
 assert (new-s.Matrix(expected)).applyfunc(s.expand)==s.zeros(7,1);assert (BN-B.subs(dict(zip(tt,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(10)
 pp8=[pf(B.extract(I,I))for I in combinations(range(10),8)];G8=s.groebner([p for p in pp8 if p],*tt,extension=s.I);z=s.symbols('z');sat=s.groebner(list(G8)+[z*t5-1],z,*tt,extension=s.I);assert all(sat.reduce(p)[1]==0 for p in [t3,t4,t6])
 E0=t0*t6-s.I*t1*t4+s.I*t2*t3;G50=s.groebner([p.subs(t5,0)for p in pp8],*tt,extension=s.I);expected50=s.groebner([t1*t6*E0,t2*t6*E0],*tt,extension=s.I);assert list(G50)==list(expected50)
 complement=[pf(B.extract(I,I))for I in combinations(range(1,10),6)]
 assert all(s.expand(p.subs({t5:0,t6:0}))==0 for p in complement)
 assert all(s.expand(p.subs({t5:0,t1:0,t2:0}))==0 for p in complement)
 assert B[0,:].subs({t0:0,t1:0,t2:0})==s.zeros(1,10)
 # Exact normalizations on the bad t5=0,t6!=0 branch.
 shift={A:1,Bb:1,C:1,D:0,E:0,F:1,u:t4/t6,v:-t3/t6}
 shifted=new.subs(shift,simultaneous=True).applyfunc(s.cancel);assert shifted[3]==shifted[4]==0;assert s.cancel(shifted[0]-E0/t6)==0
 records=[]
 for name,params in [('P',[1,0,0,0,0,1,0]),('J',[0,1,0,0,0,1,0]),('excluded',[0,1,0,0,0,0,1])]:
  BB=B.subs(dict(zip(tt,params)));FF=(Z*BB*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*FF.columnspace());R=R.T.rref()[0].T.applyfunc(s.factor)
  assert R.cols==6 and BB[:4,:].rank()==4 and s.Matrix(4,64,list(FF)).rank()==4
  rec={'case':name,'parameters':params,'relations':[[str(v)for v in row]for row in R.T.tolist()]}
  if name=='excluded':
   rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k]))for i,j in product(range(4),repeat=2)if R[4*i+j,k]]for k in range(6)];dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,3);assert dims==[1,4,10,22];rec.update(hilbert=dims,exact_quotient=cert)
  else:
   rec['PBW']=pbw(R);assert cyclic(s.Matrix(list(FF)),s.I).applyfunc(s.expand)==s.zeros(256,1)
  records.append(rec)
 # Full automorphism stabilizers, with determinant/projective equations explicit.
 actP=new.subs(dict(zip(tt,[1,0,0,0,0,1,0])));assert actP==s.Matrix([A**3*Bb,0,0,0,0,A*Bb*(C*F-D*E),0])
 actJ=new.subs(dict(zip(tt,[0,1,0,0,0,1,0])));assert (actJ-s.Matrix([-s.I*A*A*Bb*u,A*A*Bb*C,A*A*Bb*E,0,0,A*Bb*(C*F-D*E),0])).applyfunc(s.expand)==s.zeros(7,1)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All scalar +/-i c2 targets for which some common line L has U intersection Sym²L a tangent binary-quadratic pencil.',
 'all_eight_projection_kernels':reports,'full_survivor_stabilizer_action':list(map(str,new)),'three_coefficient_orbits':records,
 'P_automorphisms':'a->A*a,b->B*b,c->C*c+E*d+u*a,d->D*c+F*d+v*a; A*B nonzero, C*F-D*E=A².',
 'J_automorphisms':'a->A*a,b->B*b,c->C*c,d->A*d+D*c+v*a; A*B*C nonzero.',
 'limitations':['Secant pencils and intersection dimension1, c<=1, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all8 tangent projection kernels, six universal square obstructions, cross-type dimension drop, complete last coefficient orbits, two PBW survivors and full automorphisms')
if __name__=='__main__':main()
