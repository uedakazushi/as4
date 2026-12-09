"""Adjacent shared coefficients, x0=x2=0: full corner and ordinary orbits.
Independent audit pending; novelty unsearched.
"""
from pathlib import Path
import json,itertools
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
from verify_cy_zero_commutators_four_simple_zero_fifth_open_complete import constant_filtration
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from exact_multivariate_hilbert import FractionField,hilbert

def cubic_normal(ll,eta):
 lam,x,g,*_=setup();u=eta*(ll+2)/6
 return {**dict.fromkeys(x,0),lam:ll,g:(2*ll+1)/24,x[1]:1,x[4]:1,x[6]:u,x[11]:u/2,x[8]:eta*(ll+1)/4,x[15]:eta/s.Integer(4),x[13]:-s.Rational(1,12),x[17]:u,x[19]:ll/12}

def num(e):return s.together(e).as_numer_denom()[0]

def coverage():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();b,u,c,w,r=x[11],x[6],x[8],x[7],x[9];sat=s.symbols('sat');initial={x[1]:1,x[4]:1,x[3]:0,x[0]:0,x[2]:0};reports={};families={};K=s.QQ.frac_field(lam);lin=UnitLinear(K,[lam,lam+1])
 for e5 in [0,1]:
  retain=[b,u,c,w,r] if e5==0 else [b,c,w];base,es,tr=elimination(D,{**initial,x[5]:e5},lam,retain);reports[str(e5)]={'unit_elimination':tr,'residuals':list(map(str,es))}
  if e5==1:
   split=c*((lam+1)**2*b+lam**2*c);assert any(not(s.cancel(e/split).free_symbols-{lam}) and lin.isunit(K.from_sympy(s.cancel(e/split))) for e in es if e)
   ez=[num(e.subs(c,0)) for e in es];Gz=s.groebner(ez+[sat*lam*(lam+1)-1],sat,w,b,lam,domain=s.QQ);assert list(Gz)==[1]
   en=[num(e.subs(b,-lam**2*c/(lam+1)**2)) for e in es];G=s.groebner(en+[sat*c*lam*(lam+1)-1],sat,w,c,lam,domain=s.QQ);target=[64*c*c-1,2*lam*lam+2*lam+1,w+2*(lam+1)*c,sat*c*lam*(lam+1)-1];assert G==s.groebner(target,sat,w,c,lam,domain=s.QQ);reports['1']['groebner_basis']=list(map(str,G));values={}
   for eps in [-1,1]:
    for eta in [-1,1]:
     ll=(-1+eps*s.I)/2;cc=s.Rational(eta,8);sub={lam:ll,c:cc,b:-ll**2*cc/(ll+1)**2,w:-2*(ll+1)*cc};vv={**{k:s.cancel(s.sympify(v).subs(sub,simultaneous=True)) for k,v in base.items()},**sub};assert all(s.cancel(e.subs(vv,simultaneous=True))==0 for e in D);values[(eps,eta)]=vv
   families['imaginary']=values
  else:
   small=[num(e) for e in es if not(e.free_symbols & {w,r})];Gz=s.groebner([f.subs(u,0) for f in small]+[sat*lam*(lam+1)-1],sat,c,b,lam,domain=s.QQ)
   f=16*b*b-lam*lam;h=lam*c-(lam+1)*b;assert Gz.reduce(f)[1]==0 and Gz.reduce(s.expand(h*h))[1]==0
   Gn=s.groebner(small+[sat*u*lam*(lam+1)-1],sat,c,b,u,lam,domain=s.QQ);target=[lam*lam+lam+1,2*b-u,2*c-(lam+2)*u,12*u*u-lam-1,sat*u*lam*(lam+1)-1];assert Gn==s.groebner(target,sat,c,b,u,lam,domain=s.QQ)
   en=[num(e.subs({b:u/2,c:(lam+2)*u/2},simultaneous=True)) for e in es]+[lam*lam+lam+1,12*u*u-lam-1,sat*u*lam*(lam+1)-1];Gfull=s.groebner(en,sat,w,r,u,lam,domain=s.QQ);assert Gfull==s.groebner([w,r,lam*lam+lam+1,12*u*u-lam-1,sat*u*lam*(lam+1)-1],sat,w,r,u,lam,domain=s.QQ)
   reports['0'].update(zero_base_groebner=list(map(str,Gz)),radical_memberships=[str(f),str(h*h)],nonzero_base_groebner=list(map(str,Gn)),nonzero_full_groebner=list(map(str,Gfull)))
   bad={}
   for eta in [-1,1]:
    sub={u:0,b:eta*lam/4,c:eta*(lam+1)/4,r:0};left=[s.cancel(e.subs({u:0,b:eta*lam/4,c:eta*(lam+1)/4},simultaneous=True)) for e in es];assert any(not(s.cancel(e/r).free_symbols-{lam}) and lin.isunit(K.from_sympy(s.cancel(e/r))) for e in left if e);vv={**{k:s.cancel(s.sympify(v).subs(sub,simultaneous=True)) for k,v in base.items()},**sub};assert all(s.cancel(e.subs(vv,simultaneous=True))==0 for e in D)
    RR=R.subs(vv,simultaneous=True).applyfunc(s.cancel);field=FractionField([lam,w]);rel=[[(i//4,i%4,field.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];dims,rep=hilbert(rel,field,3);assert dims==[1,4,10,22];bad[str(eta)]={'dimensions':dims,'ranks':rep}
   reports['0']['excluded_zero_x6']=bad
   # Identify all nonzero-x6 solutions with the simple normal form.
   omega=(-1+s.sqrt(3)*s.I)/2
   for eta in [-1,1]:
    vv=cubic_normal(omega,eta);assert all(s.simplify(e.subs(vv,simultaneous=True))==0 for e in D)
    assert all(s.simplify(s.sympify(v).subs(vv,simultaneous=True)-vv.get(k,k))==0 for k,v in base.items())
 return reports,families

def imaginary_matches(values):
 lam,x,g,U,Km,A,B,C,J,D,R=setup();lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;z,h=s.symbols('z h');old=json.loads(Path('certificates/cy_zero_commutators_four_simple_imaginary_boundary_complete_certificate.json').read_text())['normal_coefficients'];reports={}
 for (eps,eta),vv in values.items():
  perm=(1,2,3,0) if eps==-1 else (2,1,3,0);P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;KK=lk*PP*Km;AA=S*A.subs(lam,vv[lam])*S.T;scale=s.cancel(2*AA[0,5]);assert s.cancel(2*AA[1,4]/scale-s.I)==0;assert s.cancel((KK*(C.subs(lam,vv[lam])+vv[g]*J)*KK.T/scale)[0,5]-s.I/8)==0
  BP=(S*B.subs(vv,simultaneous=True)*KK.T/scale).applyfunc(s.cancel);co=s.solve(list(B-BP),x,dict=True)[0];beta,b0,b5=co[x[1]],co[x[0]],co[x[5]];assert beta*b0*b5!=0;T=s.diag(1,z*beta/b0,z,beta);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(T)).applyfunc(s.cancel);hp=s.cancel(co[x[12]]*beta/z);target={s.Symbol(k):s.sympify(v) for k,v in old[str(-eps*eta)].items()};BT=B.subs(target,simultaneous=True).subs(h,hp);G=s.groebner([z*z-b0*b5],z,domain=s.QQ_I);assert all(G.reduce(num(v))[1]==0 for v in BN-BT);assert s.cancel((co[x[12]]*beta)**2/(b0*b5)-eps*s.I/32)==0
  reports[str((eps,eta))]={'permutation':perm,'diagonal':str(T),'z_squared':str(s.cancel(b0*b5)),'J_eta':-eps*eta,'J_h':str(hp),'J_h_squared':str(eps*s.I/32)}
 return reports

def cubic_actions(eta):
 lam,x,g,U,Km,A,B,C,J,D,R=setup();omega=(-1+s.sqrt(3)*s.I)/2;vv=cubic_normal(omega,eta);lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;z=s.symbols('z');B0=B.subs(vv,simultaneous=True).applyfunc(s.simplify);rows=[];excluded=[]
 for perm in itertools.permutations(range(4)):
  P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;KK=lk*PP*Km;AA=S*A.subs(lam,omega)*S.T;sc=s.simplify(2*AA[0,5]);lp=s.simplify(2*AA[1,4]/sc);gp=s.simplify((KK*(C.subs(lam,omega)+vv[g]*J)*KK.T/sc)[0,5]);BP=(S*B0*KK.T/sc).applyfunc(s.simplify);co=s.solve(list(B-BP),x,dict=True)[0];alpha,beta=co[x[4]],co[x[1]]
  if alpha==0 or beta==0:excluded.append(perm);continue
  T=s.diag(1,alpha,z,beta);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(T)).applyfunc(s.simplify);out=s.solve(list(B-BN),x,dict=True)[0];same=s.simplify(lp-omega)==0;assert same or s.simplify(lp-(omega**2))==0;ep=eta if same else -eta;target=cubic_normal(lp,ep);assert s.simplify(gp-target[g])==0;assert all(s.simplify(out[k]-v)==0 for k,v in target.items() if k not in [lam,g])
  rows.append({'permutation':perm,'lambda_prime':str(lp),'eta_prime':ep,'alpha':str(s.simplify(alpha)),'beta':str(s.simplify(beta)),'automorphism':same})
 assert len(rows)==6 and len(excluded)==18 and sum(row['automorphism'] for row in rows)==3
 return {'rows':rows,'excluded_permutations':excluded}

def main():
 report,families=coverage();print('COMPLETE CORNER COVERAGE PASS',flush=True);matches=imaginary_matches(families['imaginary']);print('FOUR IMAGINARY FIBERS IDENTIFIED',flush=True);lam,x,g,U,Km,A,B,C,J,D,R=setup();omega=(-1+s.sqrt(3)*s.I)/2;K=s.QQ.algebraic_field(s.sqrt(3)*s.I);regularity={};orbits={};normaldata={}
 for eta in [-1,1]:
  vv=cubic_normal(omega,eta);RR=R.subs(vv,simultaneous=True).applyfunc(s.simplify);common={1:(0,1,0),2:(0,2,1),8:(0,8,3),11:(3,11,3),15:(11,15,2)};edges={**common,3:(2,9,0),9:(1,10,3),10:(8,3,1)} if eta==1 else {**common,3:(1,10,1),10:(2,9,3),9:(8,3,0)};regularity[str(eta)]=constant_filtration(RR,K,edges);orbits[str(eta)]=cubic_actions(eta);normaldata[str(eta)]={str(k):str(v) for k,v in vv.items()};print('REGULAR AND COMPLETE ORBIT',eta,flush=True)
 out={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Full x1=x4=1,x0=x2=x3=0, all x5, and its monomial orbit','coverage':report,'imaginary_normalizations':matches,'new_normals':normaldata,'new_regularity':regularity,'full_new_orbits':orbits,'isomorphisms':'For lambda^2+lambda+1=0: (lambda,eta)~(lambda^2,-eta). Fixing one primitive root gives two distinct classes. Four J classes have eta=+-1 and h^2=+-i/32; all six classes distinct.','automorphisms':'New two classes: identity Gm^2, three components, full matrices u diag(1,alpha,z,beta)P_sigma from parameter-fixing action rows. J classes: scalar Gm by preceding theorem.','separation':'New normals have exactly six nonzero shared coefficients, all earlier case00 families have 0,2,4,7 or8.','limitations':['Adjacent shared chart with x2!=0 or x0!=0, full shared chart, CI(2,3),CI(2,4), global classification, independent audit and novelty remain incomplete.']}
 Path('certificates/cy_zero_commutators_four_simple_adjacent_shared_zero_corner_complete_certificate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print('PASS: full adjacent-shared zero corner, six classes, all ordinary isomorphisms')
if __name__=='__main__':main()
