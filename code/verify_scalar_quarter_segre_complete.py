"""Complete scalar +/-i Segre projection: all Jordan boundaries and algebra orbits."""
from pathlib import Path
from itertools import combinations,product,permutations
import json,sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf,pbw
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_segre_complete'

def main():
 r=json.loads((ROOT/'certificates/scalar_quarter_line_transverse_projections_certificate.json').read_text())['all_six_projection_kernels'][0]
 B=s.Matrix(r['coefficient_matrix']);Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K);tt=s.symbols('t:7');h,x,y=s.symbols('h x y');rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv()
 HL=s.Matrix([[tt[1],(tt[3]-tt[4])/2],[(tt[3]-tt[4])/2,tt[6]]]);HM=s.Matrix([[tt[2],(tt[3]+tt[4])/2],[(tt[3]+tt[4])/2,tt[5]]])
 A,C,D,E=s.symbols('A C D E');G=s.Matrix([[A,C],[D,E]]);actions=[]
 for name,GG in [('L',s.diag(G,s.eye(2))),('M',s.diag(s.eye(2),G)),('swap',s.Matrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]]))]:
  P=s.kronecker_product(GG,GG)*Z;T=ZI*P[list(rows),:];assert (P-Z*T).applyfunc(s.expand)==s.zeros(16,10);BN=(T*B*T.T).applyfunc(s.expand)
  new=[BN[4,9],BN[0,1]/4,BN[0,2]/4,BN[0,3]/4,BN[1,2]/4,BN[1,3]/4,BN[2,3]/4];assert (BN-B.subs(dict(zip(tt,new)),simultaneous=True)).applyfunc(s.expand)==s.zeros(10)
  if name!='swap':
   assert (HL.subs(dict(zip(tt,new)),simultaneous=True)-(G*HL*G.T if name=='L'else G.det()*HL)).applyfunc(s.expand)==s.zeros(2)
   assert (HM.subs(dict(zip(tt,new)),simultaneous=True)-(G*HM*G.T if name=='M'else G.det()*HM)).applyfunc(s.expand)==s.zeros(2)
   assert s.expand(new[0]-G.det()*tt[0])==0
  else:assert new==[-tt[0],tt[2],tt[1],tt[3],-tt[4],tt[6],tt[5]]
  actions.append({'case':name,'parameter_action':list(map(str,new))})
 # Every trace-free 2x2 operator is zero, nonzero nilpotent or semisimple.
 rank_records=[]
 for T,U in product('0NS',repeat=2):
  xx=x if T=='S'else s.S.Zero;yy=y if U=='S'else s.S.Zero
  sub=dict(zip(tt,[h,int(T=='N'),int(U=='N'),(xx+yy)/2,(yy-xx)/2,0,0]));BB=B.subs(sub);vs=[h]+([x]if T=='S'else[])+([y]if U=='S'else[])
  pp8=[pf(BB.extract(I,I))for I in combinations(range(10),8)];pp6=[pf(BB.extract(I,I))for I in combinations(range(10),6)];G8=s.groebner([p for p in pp8 if p],*vs,extension=s.I);G6=s.groebner([p for p in pp6 if p],*vs,extension=s.I)
  # On h=0 every rank<=6 solution has rank<=4, checked by radical membership.
  G0=s.groebner(list(G8)+[h],*vs,extension=s.I);assert all(G0.reduce(s.expand(p*p))[1]==0 for p in pp6)
  delta=xx*xx+yy*yy;cone=h*h-2*delta
  # Saturation by h: Pf8 equations are exactly the cone on h!=0.
  z=s.symbols('z');sat=s.groebner(list(G8)+[z*h-1],z,*vs,extension=s.I);assert sat.reduce(cone)[1]==0
  GC=s.groebner([cone],*vs,extension=s.I);assert all(GC.reduce(s.expand(p))[1]==0 for p in pp8)
  G6loc=s.groebner(list(G6)+[z*h-1],z,*vs,extension=s.I);assert list(G6loc)==[1]
  rank_records.append({'case':T+U,'pf8':list(map(str,G8)),'pf6':list(map(str,G6)),'h_zero_rank6_impossible':True,'h_nonzero_rank6_iff':str(cone)})
 def relation(items):
  out=s.zeros(16,1)
  for i,j,v in items:out[4*i+j]+=v
  return out
 def Rquant(q):
  vals={(0,1):1,(0,2):q,(0,3):-s.I/q,(1,2):s.I/q,(1,3):-q,(2,3):1}
  return s.Matrix.hstack(*[relation([(i,j,1),(j,i,-v)])for (i,j),v in vals.items()])
 v=s.symbols('v');h0=2*(1+v*v);x0=1+2*v-v*v;y0=1-2*v-v*v;q0=s.I*(v-s.I)/(v+s.I)
 BB=B.subs(dict(zip(tt,[h0,0,0,(x0+y0)/2,(y0-x0)/2,0,0])));F=(Z*BB*Z.T).applyfunc(s.expand);RQ=Rquant(q0);rr=RQ.T.rref()[1];assert (F-RQ*RQ[list(rr),:].inv()*F[list(rr),:]).applyfunc(s.cancel)==s.zeros(16)
 # The sole omitted point of the conic parametrization is a valid quantum point with c=3.
 BBinf=B.subs(dict(zip(tt,[2,0,0,-1,0,0,0])));Finf=Z*BBinf*Z.T;Ri=Rquant(s.I);ri=Ri.T.rref()[1];assert (Finf-Ri*Ri[list(ri),:].inv()*Finf[list(ri),:]).applyfunc(s.expand)==s.zeros(16)
 assert BBinf.rank()==6 and BBinf[:4,:].rank()==3
 q=s.symbols('q',nonzero=True);RQ=Rquant(q);MM=s.eye(4)
 vals={(0,1):1,(0,2):q,(0,3):-s.I/q,(1,2):s.I/q,(1,3):-q,(2,3):1}
 for (i,j),val in vals.items():MM[i,j]=val;MM[j,i]=1/val
 assert all(s.cancel(s.prod(MM[i,j]for j in range(4))+s.I)==0 for i in range(4))
 orbit=[]
 for p in permutations(range(4)):
  if {frozenset(p[:2]),frozenset(p[2:])}!={frozenset((0,1)),frozenset((2,3))}:continue
  qp=MM[p[0],p[2]];target={ (0,1):1,(0,2):qp,(0,3):-s.I/qp,(1,2):s.I/qp,(1,3):-qp,(2,3):1}
  assert all(s.cancel(MM[p[i],p[j]]-val)==0 for (i,j),val in target.items());orbit.append(str(qp))
 assert len(set(orbit))==8
 assert all(s.cancel((q**4+q**-4).subs(q,s.sympify(t,locals={"q":q}))-(q**4+q**-4))==0 for t in orbit)
 # Nonsemisimple survivor, including exact relation-space matching and PBW.
 qN=-(1+s.I)/s.sqrt(2);assert s.expand(qN*qN)==s.I
 RN=s.Matrix.hstack(relation([(0,1,1),(1,0,-1)]),relation([(2,3,1),(3,2,-1)]),relation([(0,2,1),(2,0,-qN)]),relation([(0,3,1),(3,0,qN)]),relation([(1,2,1),(2,1,-qN),(2,0,-qN)]),relation([(1,3,1),(3,1,qN),(3,0,-qN)]))
 BN=B.subs(dict(zip(tt,[s.sqrt(2),1,0,s.Rational(1,2),s.Rational(1,2),0,0])));GN=s.diag(s.I/2,1,1,1);FN=(s.kronecker_product(GN,GN)*Z*BN*Z.T*s.kronecker_product(GN,GN).T).applyfunc(s.expand)
 ir=RN.T.rref()[1];assert (FN-RN*RN[list(ir),:].inv()*FN[list(ir),:]).applyfunc(s.expand)==s.zeros(16)
 assert BN.rank()==6 and BN[:4,:].rank()==4 and s.Matrix(4,64,list(FN)).rank()==4
 assert cyclic(s.Matrix(list(FN)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 perm=[2,3,0,1];pcheck=pbw(RN[[4*i+j for i in perm for j in perm],:])
 # The two square roots qN and -qN define isomorphic representatives.
 GS=s.Matrix([[1,0,0,0],[0,-1,0,0],[0,0,0,1],[0,0,1,0]])
 Rneg=RN.copy()
 for col in range(2,6):
  for row in range(16):
   if row not in [2,3,6,7]:Rneg[row,col]=-Rneg[row,col]
 rp=s.kronecker_product(GS,GS)*RN;ii=Rneg.T.rref()[1];assert (rp-Rneg*Rneg[list(ii),:].inv()*rp[list(ii),:]).applyfunc(s.expand)==s.zeros(16,6)
 A,T,C,D=s.symbols('A T C D',nonzero=True);GA=s.Matrix([[A,T,0,0],[0,A,0,0],[0,0,C,0],[0,0,0,D]])
 RP=s.kronecker_product(GA,GA)*RN;assert (RP-RN*RN[list(ir),:].inv()*RP[list(ir),:]).applyfunc(s.expand)==s.zeros(16,6)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete scalar +/-i c=2 Segre projection, full coefficient and Jordan boundaries, regularity, isomorphism and automorphisms.',
 'full_actions':actions,'all_nine_Jordan_cases':rank_records,'quantum_parameter':'q nonzero, q^4!=1; orbit under q->i*q and q->1/q; invariant q^4+q^-4 !=2','quantum_eight_transforms':orbit,
 'nilpotent_survivor':{'q_squared':'i for positive sign','relations':[[str(z)for z in row]for row in RN.T.tolist()],'PBW':pcheck,'automorphisms':'a->A*a, b->A*b+T*a, c->C*c, d->D*d; A*C*D nonzero'},
 'limitations':['Line intersections of dimensions1/2, c<=1, other global strata, independent audit and novelty remain open.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n');print('PASS: full GL2xGL2 and swap actions, all9 Jordan boundary cases, quantum recognition/orbits, nilpotent PBW survivor and exact automorphisms')
if __name__=='__main__':main()
