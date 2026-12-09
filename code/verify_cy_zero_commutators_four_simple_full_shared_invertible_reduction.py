"""Full twelve-arrow, invertible top-block candidate coverage and generic AS4.
All-parameter regularity, singular top block, independent audit remain open.
"""
from pathlib import Path
from itertools import combinations,permutations
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction import normals as Tnormal
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit,unit_match
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from verify_scalar_large_commutators import cyclic

POSITIONS=[(0,0),(0,1),(1,1),(0,2),(1,2),(2,2),(3,0),(3,1),(3,2),(3,3),(4,0),(4,1),(4,2),(3,4),(4,4),(5,0),(5,1),(5,2),(5,3),(4,5),(5,5)]
SHARED=[1,3,4,6,7,10,12,13,16,17,18,19]

def normal(lam,r,x,g,eta):
 a=2*lam*lam+2*lam+1;b=2*lam+1;d=a-b*r;e=(lam+1)*r-a;f=a*r-2*lam*a-1
 vv={lam:lam,g:0,x[0]:1,x[1]:1,x[2]:(a*r-b)/d,x[3]:1,x[4]:1,x[5]:r,
 x[6]:eta*s.I*(lam+1)/(8*lam),x[8]:eta*s.I*(lam+1)/(8*lam),x[7]:eta*s.I*(lam+1)*f/(8*lam*d),
 x[10]:-eta*s.I*lam/(8*(lam+1)),x[11]:-eta*s.I*lam/(8*(lam+1)),x[12]:eta*s.I*e/(8*(lam+1)),
 x[15]:eta*s.I*b/(8*lam*(lam+1)),x[16]:-eta*s.I*a/(8*lam*(lam+1)),x[17]:eta*s.I*a/(8*lam*(lam+1)),
 x[13]:-s.Rational(1,64),x[18]:a/(64*lam**2),x[19]:a/(64*(lam+1)**2),x[20]:-b*a/(64*lam**2*(lam+1)**2),
 x[14]:-((lam+1)**2*r-a)/(64*(lam+1)**2),x[9]:-(lam+1)**2*(a*r-4*lam**2-2*lam-1)/(64*lam**2*d)}
 return {k:s.cancel(v) for k,v in vv.items()}

def block_data(data):
 lam,x,g,U,Km,A,B,C,J,D,R=data;p,q,r,h1,h2,h3=s.symbols('p q r h1 h2 h3');M=s.Matrix([[p,1,1],[1,q,1],[1,1,r]]);H=A[:3,3:];delta=s.factor(M.det());Z=s.Matrix([[0,h1,h2],[-h1,0,h3],[-h2,-h3,0]])
 N=(H.T*M.adjugate()*Z).applyfunc(s.factor);assert (M*H.T.inv()*N+N.T*H.inv()*M).applyfunc(s.expand)==s.zeros(3)
 vv={x[0]:p,x[1]:1,x[2]:q,x[3]:1,x[4]:1,x[5]:r};vv.update(dict(zip([x[6],x[7],x[8],x[10],x[11],x[12],x[15],x[16],x[17]],list(N))))
 L=B[:3,3:].subs(vv,simultaneous=True);target=(C+g*J)[:3,3:];Q=(H.T*M.adjugate()*(target-N.T*H.inv()*L)/delta).applyfunc(s.factor)
 assert (M*H.T.inv()*Q+N.T*H.inv()*L-target).applyfunc(s.cancel)==s.zeros(3)
 low=(L.T*H.T.inv()*Q+Q.T*H.inv()*L).applyfunc(s.factor);es=[low[i,j] for i in range(3) for j in range(i,3)];hs=[h1,h2,h3]
 assert all(s.Poly(s.together(e).as_numer_denom()[0],*hs).total_degree()<=1 for e in es)
 MM=s.Matrix([[s.cancel(s.diff(e,h)*16*delta) for h in hs] for e in es]);det=s.factor(MM[[0,3,5],:].det())
 expected=-256*g*lam*(8*g-lam)*(lam+1)*(p-1)*(q-1)*(r-1)*(8*g-lam-1)*delta**2;assert s.expand(det-expected)==0
 return p,q,r,hs,M,H,delta,N,L,Q,MM

def stabilizer(data):
 lam,x,g,U,Km,A,B,C,J,D,R=data;lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;rows=[];orbit=set()
 for sigma in permutations([1,2,3]):
  perm=(0,*sigma);P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;Kp=lk*PP*Km;AA=S*A*S.T;sc=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/sc);CG=(Kp*(C+g*J)*Kp.T/sc).applyfunc(s.cancel);gp=CG[0,5]
  assert (AA/sc-A.subs(lam,lp)).applyfunc(s.cancel)==s.zeros(6);assert (CG-C.subs(lam,lp)-gp*J).applyfunc(s.cancel)==s.zeros(6)
  BP=(S*B*Kp.T/sc).subs({x[1]:1,x[3]:1,x[4]:1},simultaneous=True);Td=s.diag(1,1/sc,1/sc,1/sc);TT=s.kronecker_product(Td,Td);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(Td)).applyfunc(s.cancel)
  inv={perm[j]:j for j in range(4)};expected=s.ones(3)
  for j in range(3):expected[j,j]=x[[0,2,5][inv[j+1]-1]]
  assert BN[:3,:3]==expected
  roots=[]
  for gv in [0,lam/8,(lam+1)/8]:
   image=s.cancel(gp.subs(g,gv));matched=[j for j,v in enumerate([0,lp/8,(lp+1)/8]) if s.cancel(image-v)==0];assert len(matched)==1;roots.append(matched[0])
  orbit.add(roots[0]);rows.append({'permutation':perm,'lambda_prime':str(lp),'g_prime':str(gp),'root_permutation':roots})
 assert orbit=={0,1,2};return rows

def coverage(data,blocks):
 lam,x,g,U,Km,A,B,C,J,D,R=data;p,q,r,hs,M,H,delta,N,L,Q,MM=blocks;sat=s.symbols('sat');report={'stabilizer':stabilizer(data),'delta':str(delta),'lower_linear_matrix':str(MM)}
 # Nonroot g, p=1: the three diagonal equations have a one-dimensional kernel.
 diag=s.Matrix.vstack(MM[0,:]/(8*g-lam),MM[3,:]/(8*g-lam-1),MM[5,:]/g).subs(p,1).applyfunc(s.cancel);K=s.QQ.frac_field(lam,q,r);lin=UnitLinear(K,[lam,lam+1,q-1,r-1]);ker,free,rep=lin.quotient(DomainMatrix.from_Matrix(diag).convert_to(K));assert len(free)==1
 coeff=MM.subs(p,1)*ker.to_Matrix();small=[s.together(s.cancel(e)).as_numer_denom()[0] for e in coeff if s.cancel(e)!=0];units=lam*(lam+1)*(q-1)*(r-1)*g*(8*g-lam)*(8*g-lam-1)
 G=s.groebner(small+[sat*units-1],sat,q,r,g,lam,domain=s.QQ);assert G.reduce(q*r-1)[1]==0
 hsub=dict(zip(hs,list(ker.to_Matrix())));Ns=N.subs(p,1).subs(hsub,simultaneous=True).applyfunc(s.cancel)
 assert s.cancel(Ns[2,1].subs(q,1/r))==s.cancel(Ns[2,2].subs(q,1/r))==0
 report['nonroot_g_pone']={'kernel':str(ker.to_Matrix()),'unit_pivots':rep,'small_equations':list(map(str,small)),'saturated_basis':list(map(str,G)),'obstruction':'q*r=1 forces x16=x17=0'};print('nonroot g full support excluded',flush=True)
 # Root g is moved to g=0. Necessary rank<=2 conditions retain all parameters.
 M0=MM.subs(g,0).applyfunc(s.factor);minors=[];polys=[]
 for rows in combinations(range(6),3):
  e=s.factor(M0[list(rows),:].det())
  if not e:continue
  core=s.S.One
  for f,k in s.factor_list(e)[1]:
   if any(not s.cancel(f/unit).free_symbols for unit in [lam,lam+1,delta]):continue
   core*=f**k
  polys.append(s.expand(core));minors.append({'rows':rows,'determinant':str(e),'unit_removed_core':str(s.factor(core))})
 G=s.groebner(polys+[sat*lam*(lam+1)*delta-1],sat,p,q,r,lam,domain=s.QQ)
 need=[(p-1)*(p*r-1),(p-1)*(q-r),-lam**2*q+lam**2*r+lam*p*r**2+lam*p*r+lam*q*r-lam*q-lam*r**2-lam+(p*r**2+p*r+q*r-q-r**2-1)/2]
 assert all(G.reduce(e)[1]==0 for e in need);report['gzero_minors']={'minors':minors,'saturated_basis':list(map(str,G)),'necessary_factors':list(map(str,need))}
 # p!=1 gives p*r=1,q=r; all such points have two zero shared entries.
 ss={p:1/r,q:r};K=s.QQ.frac_field(lam,r);lin=UnitLinear(K,[lam,lam+1,r,r-1]);ker,free,rep=lin.quotient(DomainMatrix.from_Matrix(M0.subs(ss,simultaneous=True).applyfunc(s.cancel)).convert_to(K));assert ker.to_Matrix()==s.Matrix([0,0,1]);Ns=N.subs(ss,simultaneous=True).subs(dict(zip(hs,list(ker.to_Matrix()))),simultaneous=True).applyfunc(s.cancel);assert Ns[0,0]==Ns[1,0]==0
 report['gzero_reciprocal']={'kernel':str(ker.to_Matrix()),'unit_pivots':rep,'obstruction':'x6=x10=0'}
 # p=1. The remaining necessary equation solves q with a forced nonzero denominator.
 a=2*lam**2+2*lam+1;b=2*lam+1;d=a-b*r;num=a*r-b;qv=num/d
 assert s.expand(b*num+a*d-4*lam**2*(lam+1)**2)==0
 assert s.expand(2*need[2].subs(p,1)+2*lam**2*(q-r)-(2*lam+1)*(q+1)*(r-1))==0
 ss={p:1,q:qv};lin=UnitLinear(K,[lam,lam+1,r-1,d]);ker,free,rep=lin.quotient(DomainMatrix.from_Matrix(M0.subs(ss,simultaneous=True).applyfunc(s.cancel)).convert_to(K));assert len(free)==1;z=s.symbols('z');hsub=dict(zip(hs,list(z*ker.to_Matrix())))
 N0=N.subs(ss,simultaneous=True).subs(hsub,simultaneous=True).applyfunc(s.cancel);vv={x[0]:1,x[1]:1,x[2]:qv,x[3]:1,x[4]:1,x[5]:r,g:0};vv.update(dict(zip([x[6],x[7],x[8],x[10],x[11],x[12],x[15],x[16],x[17]],list(N0))))
 L0=B[:3,3:].subs(vv,simultaneous=True);M1=M.subs(ss,simultaneous=True).applyfunc(s.cancel);Q0=(H.T*M1.inv()*(C[:3,3:]-N0.T*H.inv()*L0)).applyfunc(s.cancel)
 eqs=[s.factor(Q0[0,1]-Q0[1,0]),s.factor(Q0[0,2]+Q0[2,0]),s.factor(Q0[1,2]-Q0[2,1])];amp=64*lam**2*(lam+1)**4*(r-1)**2*z*z+d*d;unit=unit_match(eqs,amp,[lam,lam+1,r-1,d]);assert all(e==0 or isunit(s.cancel(e/amp),[lam,lam+1,r-1,d]) for e in eqs)
 for eta in [-1,1]:
  zv=eta*s.I*d/(8*lam*(lam+1)**2*(r-1));values={k:s.cancel(s.sympify(e).subs(z,zv)) for k,e in vv.items()};Q1=Q0.subs(z,zv).applyfunc(s.cancel);values.update(dict(zip([x[9],x[13],x[18],x[14],x[19],x[20]],[Q1[0,0],Q1[0,1],Q1[2,0],Q1[1,1],Q1[1,2],Q1[2,2]])));target=normal(lam,r,x,g,eta);assert all(s.cancel(values[k]-target[k])==0 for k in [g,*x]);assert all(s.cancel(e.subs(target,simultaneous=True))==0 for e in D)
 report['gzero_pone']={'q_value':str(qv),'forced_denominator_identity':str(4*lam**2*(lam+1)**2),'kernel':str(ker.to_Matrix()),'unit_pivots':rep,'amplitude_equation':str(amp),'amplitude_unit':unit,'full_coefficients_recovered':True};print('all full-support invertible-top candidates covered',flush=True);return report

def apolar_flat(data,vv):
 lam,x,g,U,Km,A,B,C,J,D,R=data;r=s.symbols('r');r0=(2*lam**2+2*lam+1)/(lam+1);RR=R.subs(vv,simultaneous=True).applyfunc(s.cancel);BB=B.subs(vv,simultaneous=True);W=(U*A*U.T+U*BB*Km.T+Km*BB.T*U.T+Km*C*Km.T).applyfunc(s.cancel)
 assert (W-RR*A*RR.T).applyfunc(s.cancel)==s.zeros(16);assert all(s.cancel(e)==0 for e in cyclic(s.Matrix(list(W)),1));lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;assert (lu*RR-s.eye(6)).applyfunc(s.cancel)==s.zeros(6)
 report={'rank2_split':'W=R A R^t and lu R=I6','det_A':str(s.factor(A.det())),'r0':str(r0),'minors':{}};K=s.QQ_I.frac_field(lam)
 for n in [1,3,4]:
  F=s.Matrix(4**n,4**(4-n),list(W));F0=F.subs(r,r0).applyfunc(s.cancel);M=DomainMatrix.from_Matrix(F0).convert_to(K)
  if n==1:_,piv=M.rref();rows=list(range(4));cols=list(piv)
  elif n==3:_,piv=M.transpose().rref();rows=list(piv);cols=list(range(4))
  else:rows=[next(j for j in range(256) if F0[j,0]!=0)];cols=[0]
  assert len(rows)==len(cols)=={1:4,3:4,4:1}[n];det=M.extract(rows,cols).det();assert det;report['minors'][str(n)]={'rows':rows,'cols':cols,'fiber_determinant':str(s.factor(K.to_sympy(det)))}
 perm=(3,1,2,0);P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);Sp=lu*PP*U;Kp=lk*PP*Km;AA=Sp*A*Sp.T;sc=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/sc);BP=(Sp*BB.subs(r,r0)*Kp.T/sc).applyfunc(s.cancel);Td=s.diag(1,BP[1,2],s.cancel(BP[0,0]*BP[1,2]/BP[0,1]),BP[0,1]);Total=Td*P;TT=s.kronecker_product(Total,Total);target={k:e.subs(lam,lp) for k,e in Tnormal(lam,x,g,1).items()};Rt=R.subs(target,simultaneous=True);Wt=Rt*A.subs(lam,lp)*Rt.T
 assert (TT*W.subs(r,r0)*TT.T/(sc*s.det(Td))-Wt).applyfunc(s.cancel)==s.zeros(16)
 report['T_fiber']={'permutation':perm,'diagonal':str(Td),'scale':str(s.factor(sc*s.det(Td))),'lambda_prime':str(lp),'eta_prime':1,'all256_coefficients_match':True};report['conclusion']='The finite apolar algebra is free with Hilbert1,4,6,4,1 over K[r]_(r-r0), K=QQ(i)(lambda). Its special fiber is Koszul by theorem242. The generic-flat-fiber lemma gives generic Koszulity and quadratic generation; Frobenius duality gives generic AS4.';print('apolar flat family and full T top tensor match PASS',flush=True);return report

def ordinary_isomorphisms(data,vv):
 lam,x,g,U,Km,A,B,C,J,D,R=data;r=s.symbols('r');a=2*lam**2+2*lam+1;b=2*lam+1;d=a-b*r;e=(lam+1)*r-a;f=a*r-2*lam*a-1;allowed=[lam,lam+1,r-1,a,d,e,f];lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;records=[];good=[]
 for perm in permutations(range(4)):
  P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;Kp=lk*PP*Km;AA=S*A*S.T;sc=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/sc);gp=s.cancel((Kp*C*Kp.T/sc)[0,5])
  if gp!=0:assert isunit(gp,[lam,lam+1]);continue
  BP=(S*B.subs(vv,simultaneous=True)*Kp.T/sc).applyfunc(s.cancel);co={x[j]:BP[pos] for j,pos in enumerate(POSITIONS)};Td=s.diag(1,co[x[4]],co[x[3]],co[x[1]]);assert isunit(s.det(Td),allowed);TT=s.kronecker_product(Td,Td);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(Td)).applyfunc(s.cancel);nc={x[j]:BN[pos] for j,pos in enumerate(POSITIONS)};pd=s.factor(nc[x[0]]-1);rp=s.factor(nc[x[5]]);eta=s.factor(nc[x[6]]/(s.I*(lp+1)/(8*lp)))
  row={'permutation':perm,'lambda_prime':str(lp),'p_minus_one':str(pd),'r_prime':str(rp),'eta_multiplier':str(eta),'diagonal':str(Td)}
  if pd:assert isunit(pd,allowed);row['excluded_by_unit_p_minus_one']=True
  else:
   assert eta in [-1,1];target={k:s.cancel(val.subs({lam:lp,r:rp},simultaneous=True)) for k,val in normal(lam,r,x,g,eta).items()};assert all(s.cancel(nc[k]-target[k])==0 for k in x);assert isunit(s.cancel(rp-1),allowed);assert isunit(s.cancel(2*lp**2+2*lp+1-(2*lp+1)*rp),allowed);good.append((perm,lp,rp,eta));row['all_coefficients_match']=True
  records.append(row)
 assert len(records)==8 and len(good)==4
 for perm,lp,rp,eta in good:
  if perm==(0,1,2,3):assert lp==lam and rp==r and eta==1;continue
  if eta==-1:continue
  assert s.cancel(lp+lam+1)==0;assert s.cancel(rp.subs(lam,-s.Rational(1,2))-(2-r))==0
 return {'actions':records,'ordinary_isomorphisms':'Exactly the four successful rows, for either source sign; negative source follows by conjugation.','automorphisms':'Only scalar Gm. The only sign-preserving nonidentity row would require lambda=-1/2,r=1, excluded.'}

def main():
 data=setup();lam,x,g,U,Km,A,B,C,J,D,R=data;blocks=block_data(data);p,q,r,*_=blocks;covered=coverage(data,blocks);vv=normal(lam,r,x,g,1);a=2*lam**2+2*lam+1;b=2*lam+1;d=a-b*r;e=(lam+1)*r-a;f=a*r-2*lam*a-1;domain=lam*(lam+1)*(r-1)*a*d*e*f
 assert all(isunit(vv[x[j]],[lam,lam+1,a,d,e,f]) for j in SHARED)
 flat=apolar_flat(data,vv);actions=ordinary_isomorphisms(data,vv)
 out={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All twelve shared entries nonzero, x1=x3=x4=1, det top3x3 B nonzero, and full monomial orbit','normal_domain':str(domain)+' != 0','normal_coefficients':{str(eta):{str(k):str(v) for k,v in normal(lam,r,x,g,eta).items()} for eta in [-1,1]},'coverage':covered,'generic_regularity':flat,'ordinary_isomorphisms':actions,'limitations':['Only rational-function-field generic regularity; all algebraic parameter values unresolved.','Singular top block, other geometric types, independent audit, novelty search and global classification incomplete.']}
 (Path(__file__).resolve().parents[1]/'certificates/cy_zero_commutators_four_simple_full_shared_invertible_reduction_certificate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print('PASS: invertible full-shared candidate coverage, generic regularity, all ordinary isomorphisms and scalar automorphisms')

if __name__=='__main__':main()
