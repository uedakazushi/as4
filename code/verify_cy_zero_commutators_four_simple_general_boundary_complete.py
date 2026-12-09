"""General determinant boundary: normalizing quadrics, all fibers, complete orbits.
Independent audit pending; novelty unsearched.
"""
from pathlib import Path
import sys,json,itertools

import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_triple31_subregular import normalizer,add,scale
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
from verify_cy_zero_commutators_four_simple_imaginary_boundary_complete import custom_filtration

def data(t):
 R=s.zeros(16,6)
 def put(j,terms):
  for word,v in terms.items():R[4*'abcd'.index(word[0])+'abcd'.index(word[1]),j]=v
 put(0,{'aa':1,'bb':1,'cd':t/16,'dc':t/16})
 put(1,{'ab':1,'ba':1,'cc':-s.Rational(1,16),'dd':-s.Rational(1,16)})
 put(2,{'ac':1,'ca':1});put(3,{'ad':1,'da':-1})
 put(4,{'bc':1,'cb':1,'da':-2*t});put(5,{'bd':1,'db':1})
 Q=s.zeros(16,4);Q[0,0]=Q[15,1]=1;Q[10,2]=1;Q[4,2]=-16*(1+s.I);Q[14,3]=1;Q[11,3]=s.I
 return R,Q

def structural_checks():
 t=s.symbols('t');R,Q=data(t);K=s.QQ_I.frac_field(t);linear=UnitLinear(K,[1-t,1+t]);normal=[]
 for stage,rel,indices,sigmas,expected in [(0,R,[0,1],[[1]*4]*2,20),(2,R.row_join(Q[:,:2]),[2,3],[[s.I,-s.I,1,-1],[-1,1,s.I,-s.I]],12)]:
  M=s.Matrix.hstack(s.kronecker_product(rel,s.eye(4)),s.kronecker_product(s.eye(4),rel)).T
  C,free,rep=linear.quotient(DomainMatrix.from_Matrix(M).convert_to(K));assert len(free)==expected
  for j,sigma in zip(indices,sigmas):
   for k in range(4):
    w=s.kronecker_product(Q[:,j],s.eye(4)[:,k])-sigma[k]*s.kronecker_product(s.eye(4)[:,k],Q[:,j]);assert (DomainMatrix.from_Matrix(w.T).convert_to(K)*C).is_zero_matrix
   P=s.diag(*sigma);assert s.Matrix.hstack(rel,s.kronecker_product(P,P)*rel).rank()==rel.rank()
  normal.append({'stage':stage,'cubic_quotient_dimension':len(free),'unit_elimination':rep})
 assert s.kronecker_product(s.diag(-1,1,s.I,-s.I),s.diag(-1,1,s.I,-s.I))*Q[:,2]==-Q[:,2]
 F=R.row_join(Q);S=s.Matrix.hstack(*F.T.nullspace());pbw={}
 for name,rel in [('finite_quotient',F),('dual',S)]:
  perm=(0,2,1,3);cols=[4*i+j for i in perm for j in perm];rr,piv=rel.T[:,cols].rref();rules={}
  for n,p in enumerate(piv):rules[(cols[p]//4,cols[p]%4)]={(cols[j]//4,cols[j]%4):s.cancel(-rr[n,j]) for j in range(16) if j!=p and rr[n,j]}
  norm,red=normalizer(rules);diamonds=[w for w in itertools.product(range(4),repeat=3) if w[:2] in rules and w[1:] in rules]
  assert all(add(red(w,0),scale(red(w,1),-1))=={} for w in diamonds)
  for rule in rules.values():
   for co in rule.values():assert s.Poly(s.together(co).as_numer_denom()[1],t).degree()==0
  counts=[sum(all(w[j:j+2] not in rules for j in range(n-1)) for w in itertools.product(range(4),repeat=n)) for n in range(6)]
  assert counts==([1,4,6,4,1,0] if name=='finite_quotient' else [1,4,10,20,35,56])
  expected={(perm[i],perm[j]) for i in range(4) for j in range(i+1,4)}
  if name=='finite_quotient':expected|={(i,i) for i in range(4)}
  assert set(rules)==expected
  pbw[name]={'order':perm,'leading_words':[''.join('abcd'[i] for i in w) for w in rules],'diamond_count':len(diamonds),'first_dimensions':counts,'rules':{''.join('abcd'[i] for i in w):{''.join('abcd'[i] for i in v):str(c) for v,c in rr.items()} for w,rr in rules.items()}}
 lam,x,g,U,Km,A,B,C,J,D,original=setup();vals={**dict.fromkeys(x,0),g:s.Rational(1,8),x[0]:1,x[1]:1,x[2]:1,x[5]:1,x[9]:(lam**2-1)/16,x[10]:-s.I*lam**2/(4*(lam+1)),x[16]:-s.I/(4*(lam+1)),x[15]:s.I*lam/(4*(lam+1)),x[11]:s.I*lam/(4*(lam+1)),x[14]:lam**4/(16*(lam+1)**2),x[19]:lam**2/(16*(lam+1)**2),x[20]:1/(16*(lam+1)**2)}
 assert all(s.cancel(v.subs(vals,simultaneous=True))==0 for v in D)
 RR=original.subs(vals,simultaneous=True).applyfunc(s.cancel);k=lam/(4*(lam+1));phi=s.Matrix([[0,0,0,1],[0,0,lam*k,0],[0,k/lam,0,0],[-k*k,0,0,0]]);P=s.Matrix([[1,1,0,0],[0,0,lam,-lam],[0,0,1,1],[s.I*k,-s.I*k,0,0]])
 lu=(U.T*U).inv()*U.T;assert ((s.eye(16)-RR*lu)*s.kronecker_product(phi,phi)*RR).applyfunc(s.cancel)==s.zeros(16,6)
 twisted=s.kronecker_product(P.inv(),P.inv())*s.kronecker_product(s.eye(4),phi)*RR
 assert s.Matrix.hstack(twisted,R.subs(t,(lam-1)/(lam+1))).rank()==6
 flat=custom_filtration(R,K,[1-t,1+t],{});flat['ring']='QQ(i)[t,(1-t^2)^-1]; pivots only units in this localization'
 for pairing in flat['Frobenius_pairings']:assert linear.isunit(K.from_sympy(s.factor(s.sympify(pairing['determinant']))))
 return {'finite_dual_flat_Frobenius_all_t':flat,'domain':'t !=1,-1','candidate':{str(k):str(v) for k,v in vals.items()},'twist_automorphism':str(phi),'basis_change':str(P),'normal_quadrics':['a^2','d^2','c^2-16(1+i)ba','dc+i cd'],'normality_checks':normal,'PBW':pbw}, vals

def zero_fiber():
 t=s.symbols('t');R,Q=data(t);W=s.zeros(16,6)
 # The six relations have independent aa, ab, ac, ad, bc, bd coefficients at every t.
 assert R.extract([0,1,2,3,6,7],range(6))==s.eye(6)
 for n,(i,j) in enumerate(itertools.combinations(range(4),2)):W[4*i+j,n]=1;W[4*j+i,n]=1 if (i,j)==(0,3) else -1
 N=s.zeros(16,4);N[0,0]=1;N[5,0]=-1;N[15,1]=1;N[10,1]=-1;N[11,2]=1;N[1,3]=1;N[10,3]=16
 E=W.row_join(N);assert E.rank()==10 and R.subs(t,0).T*E==s.zeros(6,10)
 K=s.QQ_I.frac_field(t);lin=UnitLinear(K,[]);reports=[]
 for n,sg in enumerate([[1]*4,[1]*4,[-1,1,1,1],[1,1,1,-1]]):
  rel=W.row_join(N[:,:n]);M=s.Matrix.hstack(s.kronecker_product(rel,s.eye(4)),s.kronecker_product(s.eye(4),rel)).T;C,free,rep=lin.quotient(DomainMatrix.from_Matrix(M).convert_to(K))
  for k in range(4):
   v=s.kronecker_product(N[:,n],s.eye(4)[:,k])-sg[k]*s.kronecker_product(s.eye(4)[:,k],N[:,n]);assert (DomainMatrix.from_Matrix(v.T).convert_to(K)*C).is_zero_matrix
  P=s.diag(*sg);assert s.Matrix.hstack(rel,s.kronecker_product(P,P)*rel).rank()==rel.cols
  reports.append({'index':n,'sigma':sg,'cubic_dimension':len(free),'unit_report':rep})
 return {'ambient':'Quantum polynomial ring: b,c central, ad+da=0','quadrics':['a^2-b^2','d^2-c^2','cd','ab+16c^2'],'dual_relation_space_equality':True,'normality':reports,'regularity_reason':'Ambient HS=(1-z)^-4 and quotient HS=(1+z)^4 force all annihilators zero in the normal-sequence Hilbert identity. Quadratic normal regular descent gives Koszul.'}

def coverage(vals):
 lam,x,g,U,Km,A,B,C,J,D,R=setup();initial={x[0]:1,x[1]:1,x[2]:1,x[5]:1,x[3]:0,x[4]:0}
 base,eqs,trace=elimination(D,initial,lam,[x[12],x[14],x[15],x[16],x[9]])
 assert s.cancel(eqs[1]+eqs[3]-(lam+1)*(16*(x[15]-x[16])**2+1)/8)==0
 signed={**initial,x[16]:x[15]-s.I/4};bs,es,ts=elimination(D,signed,lam,[x[12],x[14],x[9]])
 fac=x[9]*(16*x[9]-lam**2+1);K=s.QQ_I.frac_field(lam);linear=UnitLinear(K,[lam,lam+1]);ratios=[s.cancel(e/fac) for e in es if e]
 assert any(not(q.free_symbols-{lam}) and linear.isunit(K.from_sympy(q)) for q in ratios)
 def gb(equations):
  u=s.symbols('sat');return s.groebner([s.together(e).as_numer_denom()[0] for e in equations]+[u*lam*(lam+1)-1],u,x[14],x[12],lam,domain=s.QQ_I)
 er=[s.cancel(e.subs(x[9],(lam**2-1)/16)) for e in es];target=[x[12],16*(lam+1)**2*x[14]-lam**4];G=gb(er);assert G==gb(target)
 ez=[s.cancel(e.subs(x[9],0)) for e in es];target0=[(lam-1)*(lam**2+1),x[12]*(lam**2+1),16*(lam+1)**2*(x[14]-x[12]**2)-lam**2];G0=gb(ez);assert G0==gb(target0)
 assert all(s.cancel(s.sympify(v).subs(vals,simultaneous=True)-vals.get(k,k))==0 for k,v in bs.items())
 # The two imaginary fibers, including eta and h, are precisely the previous
 # theorem's normal forms; lambda=-i is moved to lambda=i by (bc).
 h=s.symbols('h');lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;imag=[]
 for ll in [s.I,-s.I]:
  sub={lam:ll,x[9]:0,x[12]:h,x[14]:h*h+ll/32};vv={**initial,**{k:s.cancel(s.sympify(v).subs(sub,simultaneous=True)) for k,v in bs.items()},**sub};assert all(s.cancel(v.subs(vv,simultaneous=True))==0 for v in D)
  imag.append(vv)
 Bplus=B.subs(imag[0],simultaneous=True);Bminus=B.subs(imag[1],simultaneous=True);P=s.eye(4)[:,(0,2,1,3)];T=s.diag(1,s.I,s.I,s.I)*P;TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;AA=ST*A.subs(lam,-s.I)*ST.T;scale=s.factor(2*AA[0,5]);assert s.cancel(2*AA[1,4]/scale-s.I)==0;BN=(ST*Bminus*KT.T/scale).applyfunc(s.cancel)
 matches=[]
 targetvals=imag[0]
 for eta in [1,-1]:
  vv={**targetvals,**{x[j]:eta*targetvals[x[j]] for j in [10,11,13,15,16,18]}}
  for hh in [h,-h,s.I*h,-s.I*h]:
   if (BN-B.subs(vv,simultaneous=True).subs(h,hh)).applyfunc(s.cancel)==s.zeros(6):matches.append((eta,str(hh)))
 assert matches
 return {'initial_unit_elimination':trace,'signed_unit_elimination':ts,'signed_remaining_equations':list(map(str,es)),'first_split':'16(x15-x16)^2+1=0','second_split':str(fac),'r1_branch_groebner_basis':list(map(str,G)),'zero_branch_groebner_basis':list(map(str,G0)),'zero_branch_equivalent_equations':list(map(str,target0)),'minus_i_to_plus_i':{'matrix':str(T),'matches':matches},'negative_sign':'Galois conjugation i -> -i, formal lambda fixed; same coverage.'}

def isomorphisms(vals):
 lam,x,g,U,Km,A,B,C,J,D,R=setup();B0=B.subs(vals,simultaneous=True).applyfunc(s.cancel);lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;z=s.symbols('z');rows=[];excluded=[];K=s.QQ_I.frac_field(lam);lin=UnitLinear(K,[lam,lam+1])
 for perm in itertools.permutations(range(4)):
  P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;KK=lk*PP*Km;AA=S*A*S.T;scale=s.factor(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/scale);gp=s.cancel((KK*(C+J/8)*KK.T/scale)[0,5])
  if s.cancel(gp-s.Rational(1,8)):
   assert lin.isunit(K.from_sympy(gp-s.Rational(1,8)));excluded.append({'permutation':perm,'g_residual':str(s.factor(gp-s.Rational(1,8)))});continue
  BP=(S*B0*KK.T/scale).applyfunc(s.cancel);sol=s.solve(list(B-BP),x,dict=True)[0];beta=sol[x[1]];b0=sol[x[0]];b5=sol[x[5]];assert s.cancel(b0*sol[x[2]]-beta**2)==0
  assert lin.isunit(K.from_sympy(beta)) and lin.isunit(K.from_sympy(b0));T=s.diag(1,z*beta/b0,z,beta);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(T)).applyfunc(s.cancel);G=s.groebner([z*z-b0*b5],z,domain=K);matches=[]
  for eta in [-1,1]:
   target=B0.xreplace({s.I:eta*s.I}).subs(lam,lp)
   if all(G.reduce(s.together(v).as_numer_denom()[0])[1]==0 for v in BN-target):matches.append(eta)
  assert len(matches)==1 and (s.cancel(lp-lam)==0 or s.cancel(lp-1/lam)==0)
  flip=matches[0]==-1;assert lin.isunit(K.from_sympy(b5/(lam-1) if flip else b5));rows.append({'permutation':perm,'lambda_prime':str(lp),'eta_multiplier':matches[0],'beta':str(s.factor(beta)),'b0':str(s.factor(b0)),'b5':str(s.factor(b5)),'restriction':'lambda !=1' if flip else 'none'})
 assert len(rows)==8 and len(excluded)==16
 assert sum(r['eta_multiplier']==1 and s.cancel(s.sympify(r['lambda_prime'])-lam)==0 for r in rows)==2
 assert sum(r['eta_multiplier']==1 for r in rows)==4
 return {'full_action':rows,'excluded_permutations':excluded,'isomorphism_condition':'lambda_prime in {lambda,1/lambda}; if lambda=1 also eta_prime=eta. No sign restriction otherwise.','automorphisms':'u diag(1,z beta/b0,z,beta)P_sigma for eta-preserving, lambda-preserving rows, z^2=b0*b5, u!=0. Identity Gm; 4 components for lambda!=1 and 8 for lambda=1.'}

def main():
 structural,vals=structural_checks();print('ALL-FIBER STRUCTURE PASS',flush=True);zero=zero_fiber();print('T0 NORMAL SEQUENCE PASS',flush=True);cover=coverage(vals);print('FULL DETERMINANT BOUNDARY COVERAGE PASS',flush=True);iso=isomorphisms(vals);print('FULL ISOMORPHISMS PASS',flush=True)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Normalized x0=x1=x2=x5=1,x3=x4=0, all lambda!=0,-1, and full monomial orbit; combined with preceding imaginary-boundary theorem.','structure':structural,'zero_fiber':zero,'coverage':cover,'isomorphisms':iso,'regularity_argument':'Finite-flat deformation at t0 gives generic Koszul. Normalizing primal quadrics and PBW quotient give all-fiber Hilbert upper bound; generic semicontinuity gives lower bound. Equality forces regularity. Dual normal quadrics lift from PBW algebra F!; equal Hilbert series force dual regularity; quadratic normal-regular descent proves Koszul. Frobenius dual implies AS4.','limitations':['Other shared charts, x5=0, CI(2,3),CI(2,4), independent audit, novelty and global classification incomplete.']}
 Path('certificates/cy_zero_commutators_four_simple_general_boundary_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: general determinant boundary regularity, all fibers and all ordinary isomorphisms')
if __name__=='__main__':main()
