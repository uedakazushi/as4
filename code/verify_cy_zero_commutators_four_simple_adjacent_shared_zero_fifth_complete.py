"""Full adjacent shared x5-zero chart and exact reduction of transposed charts.
Independent audit pending; novelty unsearched.
"""
from pathlib import Path
import json
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from exact_multivariate_hilbert import FractionField,hilbert

def num(e):return s.together(e).as_numer_denom()[0]

def coverage():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();p,u,c,b=x[2],x[6],x[8],x[11];sat=s.symbols('sat');ini={x[0]:1,x[1]:1,x[4]:1,x[3]:0,x[5]:0}
 base,es,tr=elimination(D,ini,lam,[p,u,c,b]);K=s.QQ.frac_field(lam);lin=UnitLinear(K,[lam,lam+1])
 def has_unit(eqs,target):
  for e in eqs:
   rr=s.cancel(e/target)
   if rr and not(rr.free_symbols-{lam}) and lin.isunit(K.from_sympy(rr)):return str(rr)
  raise AssertionError(('missing factor',target))
 split=(lam*c-(lam+1)*b)*(lam*lam*c-(lam*lam-1)*b);unit=has_unit(es,split)
 az=[s.cancel(e.subs({b:0,c:0},simultaneous=True)) for e in es];Gz=s.groebner([num(e) for e in az]+[sat*lam*(lam+1)-1],sat,p,u,lam,domain=s.QQ);assert list(Gz)==[1]
 aa=[s.cancel(e.subs(b,lam*c/(lam+1))) for e in es];au=has_unit(aa,c*(2*lam+1)*(16*c*c-(lam+1)**2))
 bb=[s.cancel(e.subs(c,(lam*lam-1)*b/lam**2)) for e in es];bu=has_unit(bb,b*(16*(lam-1)**2*b*b-lam**4))
 # In branch B, b=0 is already impossible. At lambda=1 the remaining factor is -1.
 special=[num(e.subs({lam:-s.Rational(1,2),b:-c},simultaneous=True)) for e in es];Gs=s.groebner(special,sat,p,u,c,domain=s.QQ)
 assert Gs==s.groebner([p-1,u,64*c*c-1],sat,p,u,c,domain=s.QQ)
 report={'unit_elimination':tr,'residuals':list(map(str,es)),'first_split':str(split),'first_split_unit':unit,'zero_b_c_groebner':list(map(str,Gz)),'A_factor_unit':au,'B_factor_unit':bu,'lambda_minus_half_groebner':list(map(str,Gs)),'branches':{}}
 bad={};specials={}
 def values(sub):
  vv={**{k:s.cancel(s.sympify(v).subs(sub,simultaneous=True)) for k,v in base.items()},**sub};assert all(s.cancel(e.subs(vv,simultaneous=True))==0 for e in D);return vv
 def exclude(tag,vv,degree,expected):
  RR=R.subs(vv,simultaneous=True).applyfunc(s.cancel);field=FractionField([lam]);rels=[[(i//4,i%4,field.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];dims,rep=hilbert(rels,field,degree);assert dims==expected;bad[tag]={'values':{str(k):str(v) for k,v in vv.items()},'dimensions':dims,'exact_ranks':rep}
 for eta in [-1,1]:
  for tag in ['A','B']:
   sub={c:eta*(lam+1)/4,b:eta*lam/4 if tag=='A' else eta*lam**2/(4*(lam-1))};ee=[num(e.subs(sub,simultaneous=True)) for e in es];units=lam*(lam+1)*(1 if tag=='A' else lam-1);G=s.groebner(ee+[sat*units-1],sat,p,u,lam,domain=s.QQ)
   target=[u,p-1 if tag=='A' else (p-1)*(lam*lam+1),sat*units-1];assert G==s.groebner(target,sat,p,u,lam,domain=s.QQ);report['branches'][tag+str(eta)]=list(map(str,G));vv=values({**sub,u:0,p:1});exclude(tag+str(eta),vv,3 if tag=='A' else 4,[1,4,10,21] if tag=='A' else [1,4,10,20,37])
   if tag=='B':
    for eps in [-1,1]:
     ll=eps*s.I;ss={k:s.cancel(v.subs(lam,ll)) for k,v in sub.items()};specials[(eps,eta)]=values({**ss,lam:ll,u:0})
 report['excluded_families']=bad;print('ALL FIFTH-ZERO BRANCHES COVERED',flush=True);return report,specials

def identify(specials):
 lam,x,g,U,Km,A,B,C,J,D,R=setup();lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;p,z,h=s.symbols('p z h');old=json.loads(Path('certificates/cy_zero_commutators_four_simple_imaginary_boundary_complete_certificate.json').read_text())['normal_coefficients'];reports={}
 for (eps,eta),source in specials.items():
  vv={k:s.cancel(s.sympify(v).subs(x[2],p)) for k,v in source.items()};vv[x[2]]=p;perm=(2,0,3,1) if eps==-1 else (1,0,3,2);P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;KK=lk*PP*Km;AA=S*A.subs(lam,vv[lam])*S.T;sc=s.cancel(2*AA[0,5]);assert s.cancel(2*AA[1,4]/sc-s.I)==0;assert s.cancel((KK*(C.subs(lam,vv[lam])+vv[g]*J)*KK.T/sc)[0,5]-s.I/8)==0
  BP=(S*B.subs(vv,simultaneous=True)*KK.T/sc).applyfunc(s.cancel);co=s.solve(list(B-BP),x,dict=True)[0];beta,b0,b5=co[x[1]],co[x[0]],co[x[5]];K=s.QQ_I.frac_field(p);lin=UnitLinear(K,[p-1]);assert all(lin.isunit(K.from_sympy(v)) for v in [beta,b0,b5]);T=s.diag(1,z*beta/b0,z,beta);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(T)).applyfunc(s.cancel);hp=s.cancel(co[x[12]]*beta/z);ej=-eps*eta;target={s.Symbol(k):s.sympify(v) for k,v in old[str(ej)].items()};BT=B.subs(target,simultaneous=True).subs(h,hp);G=s.groebner([z*z-b0*b5],z,domain=s.QQ_I.frac_field(p));assert all(G.reduce(num(v))[1]==0 for v in BN-BT);hsq=eps*s.I*(p-1)/32;assert s.cancel((co[x[12]]*beta)**2/(b0*b5)-hsq)==0
  reports[str((eps,eta))]={'source_values':{str(k):str(v) for k,v in vv.items()},'permutation':perm,'diagonal':str(T),'z_squared':str(s.factor(b0*b5)),'J_eta':ej,'J_h':str(hp),'J_h_squared':str(hsq),'allowed_units':['p-1']};print('EXACT J MATCH',eps,eta,flush=True)
 return reports

def transposed_chart():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;y=s.symbols('y0:21');ren=dict(zip(x,y));ini={y[1]:1,y[3]:1,y[4]:0};perm=(0,2,1,3);P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;KK=lk*PP*Km;AA=S*A*S.T;sc=s.cancel(2*AA[0,5]);assert s.cancel(2*AA[1,4]/sc-1/lam)==0;gp=s.cancel((KK*(C+g*J)*KK.T/sc)[0,5]);assert s.cancel(gp-(-8*g+lam+1)/(8*lam))==0
 assert all(s.cancel(e)==0 for e in AA/sc-A.subs(lam,1/lam))
 assert all(s.cancel(e)==0 for e in KK*(C+g*J)*KK.T/sc-C.subs(lam,1/lam)-gp*J)
 # Source symbols are distinct from target coefficients; this is not a fixed-point solve.
 BP=(S*B.subs(ren,simultaneous=True).subs(ini)*KK.T/sc).applyfunc(s.cancel);T=s.diag(1,1/lam,1,1/lam);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(T)).applyfunc(s.cancel);out=s.solve(list(B-BN),x,dict=True)[0];assert out[x[1]]==out[x[4]]==1 and out[x[3]]==0;assert out[x[0]]==y[2]/lam and out[x[2]]==lam*y[0] and out[x[5]]==y[5]/lam
 return {'source_chart':'x1=x3=1,x4=0','target_chart':'x1=x4=1,x3=0','permutation':perm,'diagonal':str(T),'lambda_prime':str(1/lam),'g_prime':str(gp),'all_coefficients':{str(k):str(v) for k,v in out.items()},'invertibility':'det(T)=lambda^(-2), lambda!=0; transformation preserves all tensor coefficient blocks and relation space.'}

def main():
 report,specials=coverage();matches=identify(specials);transpose=transposed_chart()
 for prior in ['imaginary_boundary','adjacent_shared_zero_first']:
  assert json.loads(Path('certificates/cy_zero_commutators_four_simple_'+prior+'_complete_certificate.json').read_text())['status']=='PASS'
 out={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Entire x1=x4=1,x3=x5=0, arbitrary x0,x2, and monomial orbit; x0 nonzero normalized to1','coverage':report,'J_identifications':matches,'transposed_chart_reduction':transpose,'classification':'Two L classes at x0=x2=0, together with the full J_eta,h families, eta=+-1,h!=0. For x0!=0 only J occurs.','surjectivity':'At eps=1, p=1-32*i*h^2 covers every h!=0 with p!=1; eta=-sigma.','regularity':'Actual invertible monomial equivalence to previously proved L/J; no finite Hilbert-match inference.','isomorphisms_and_automorphisms':'Inherited full necessary and sufficient ordinary isomorphisms and automorphism groups of L and J.','limitations':['Adjacent shared x0*x5!=0, full shared chart, CI(2,3),CI(2,4), global classification, independent audit and novelty remain incomplete.']}
 Path('certificates/cy_zero_commutators_four_simple_adjacent_shared_zero_fifth_complete_certificate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print('PASS: entire adjacent shared fifth-zero chart; exact transposed-chart reduction')

if __name__=='__main__':main()
