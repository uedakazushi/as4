"""Full adjacent-shared x0=0 chart, including x2=0 and every special value.
Exact computations; independent audit pending; novelty unsearched.
"""
from pathlib import Path
import json,itertools
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from exact_multivariate_hilbert import FractionField,hilbert

def num(e):return s.together(e).as_numer_denom()[0]

def build():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();b,f,u,w,c,r=x[11],x[5],x[6],x[7],x[8],x[9];sat=s.symbols('sat')
 ini={x[1]:1,x[4]:1,x[3]:0,x[0]:0,x[2]:1};base,es,tr=elimination(D,ini,lam,[b,f,u,w,c,r]);report={'unit_elimination':tr,'residuals':list(map(str,es))}
 K=s.QQ.frac_field(lam,f,u);lin=UnitLinear(K,[lam,lam+1,f,u])
 def has_unit_equation(eqs,target):
  for e in eqs:
   ratio=s.cancel(e/target)
   if ratio and not(ratio.free_symbols-{lam,f,u}) and lin.isunit(K.from_sympy(ratio)):return str(ratio)
  raise AssertionError(('missing unit equation',target))
 def values(sub):
  vv={**{k:s.cancel(s.sympify(v).subs(sub,simultaneous=True)) for k,v in base.items()},**sub};assert all(s.cancel(e.subs(vv,simultaneous=True))==0 for e in D);return vv
 bad={}
 def exclude(tag,sub,degree,expected):
  vv=values(sub);RR=R.subs(vv,simultaneous=True).applyfunc(s.cancel);params=sorted(RR.free_symbols,key=str);field=FractionField(params);rels=[[(i//4,i%4,field.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];dims,rep=hilbert(rels,field,degree);assert dims==expected;bad[tag]={'values':{str(k):str(v) for k,v in vv.items()},'field_parameters':list(map(str,params)),'dimensions':dims,'exact_ranks':rep}
 # x5=0: base coefficients split at x6=0. No parameter-only generic division.
 e0=[s.cancel(e.subs(f,0)) for e in es];small=[num(e) for e in e0 if e and not(e.free_symbols & {w,r})]
 G0=s.groebner([e.subs(u,0) for e in small]+[sat*lam*(lam+1)-1],sat,c,b,lam,domain=s.QQ)
 assert G0.reduce(16*b*b-lam*lam)[1]==0 and G0.reduce(s.expand((lam*c-(lam+1)*b)**2))[1]==0
 Gn=s.groebner(small+[sat*u*lam*(lam+1)-1],sat,c,b,u,lam,domain=s.QQ)
 target=[lam*lam+lam+1,2*b-u,2*c-(lam+2)*u,12*u*u-lam-1,sat*u*lam*(lam+1)-1]
 assert Gn==s.groebner(target,sat,c,b,u,lam,domain=s.QQ)
 full=[num(e.subs({b:u/2,c:(lam+2)*u/2},simultaneous=True)) for e in e0]+[lam*lam+lam+1,12*u*u-lam-1,sat*u*lam*(lam+1)-1]
 Gfull=s.groebner(full,sat,w,r,u,lam,domain=s.QQ);assert list(Gfull)==[1]
 report['x5_zero']={'zero_x6_base':list(map(str,G0)),'radical_memberships':[str(16*b*b-lam*lam),str((lam*c-(lam+1)*b)**2)],'nonzero_x6_base':list(map(str,Gn)),'nonzero_x6_full':list(map(str,Gfull))}
 for eta in [-1,1]:
  sub={f:0,u:0,b:eta*lam/4,c:eta*(lam+1)/4};left=[s.cancel(e.subs(sub,simultaneous=True)) for e in es];has_unit_equation(left,r);exclude('x5_zero_x6_zero_'+str(eta),{**sub,r:0},3,[1,4,10,22])
 # x5 nonzero forces c=u; x6=0 has exactly a simple one-parameter family.
 report['initial_split_unit']=has_unit_equation(es,f*(u-c));en=[s.cancel(e.subs(c,u)) for e in es]
 report['second_split_unit']=has_unit_equation(en,f*u*((lam+1)**2*b+lam**2*u))
 ez=[num(e.subs(u,0)) for e in en];Gz=s.groebner(ez+[sat*f*lam*(lam+1)-1],sat,b,f,w,r,lam,domain=s.QQ)
 target=[16*b*b-lam*lam,lam*w-(lam+1)*b,f-1,r,sat*f*lam*(lam+1)-1]
 assert Gz==s.groebner(target,sat,b,f,w,r,lam,domain=s.QQ);report['x5_nonzero_x6_zero']=list(map(str,Gz))
 for eta in [-1,1]:exclude('x5_nonzero_x6_zero_'+str(eta),{f:1,u:0,c:0,b:eta*lam/4,w:eta*(lam+1)/4,r:0},3,[1,4,10,21])
 # Both nonzero: two linear pivots, then a quadratic equation for u.
 bn=-lam**2*u/(lam+1)**2;en=[s.cancel(e.subs(b,bn)) for e in en];rv=(lam+1)**2/(16*f)-u*u+2*u*w
 report['r_pivot_unit']=has_unit_equation(en,r-rv);er=[s.cancel(e.subs(r,rv)) for e in en];wv=u-(2*lam+1)*u/(f*(lam+1));report['w_pivot_unit']=has_unit_equation(er,w-wv)
 rr=s.cancel(rv.subs(w,wv));after=[s.factor(s.cancel(e.subs(w,wv))) for e in er];quad=16*(2*lam+1)**2*u*u-(lam+1)**4;report['u_quadratic_unit']=has_unit_equation(after,quad);report['after_linear_pivots']=list(map(str,after))
 specials={};report['last_ideals']={}
 for eta in [-1,1]:
  uv=eta*(lam+1)**2/(4*(2*lam+1));sub={u:uv,c:uv,b:s.cancel(bn.subs(u,uv)),w:s.cancel(wv.subs(u,uv)),r:s.cancel(rr.subs(u,uv))};left=[s.factor(s.cancel(e.subs(sub,simultaneous=True))) for e in es]
  satrel=sat*f*lam*(lam+1)*(2*lam+1)-1;G=s.groebner([num(e) for e in left]+[satrel],sat,f,lam,domain=s.QQ);target=s.groebner([(f-1)*(2*lam*lam+2*lam+1),satrel],sat,f,lam,domain=s.QQ);assert G==target
  report['last_ideals'][str(eta)]={'residuals':list(map(str,left)),'groebner':list(map(str,G))}
  at1={k:s.cancel(s.sympify(v).subs(f,1)) for k,v in sub.items()};exclude('x5_one_x6_nonzero_'+str(eta),{**at1,f:1},4,[1,4,10,20,37])
  for eps in [-1,1]:
   ll=(-1+eps*s.I)/2;ss={k:s.cancel(s.sympify(v).subs(lam,ll)) for k,v in sub.items()};specials[(eps,eta)]=values({**ss,lam:ll})
 report['excluded_families']=bad;print('COMPLETE BRANCH COVERAGE PASS',flush=True)
 return report,specials

def identify(specials):
 lam,x,g,U,Km,A,B,C,J,D,R=setup();lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;f,z,h=s.symbols('f z h');old=json.loads(Path('certificates/cy_zero_commutators_four_simple_imaginary_boundary_complete_certificate.json').read_text())['normal_coefficients'];reports={}
 for (eps,eta),source in specials.items():
  vv={k:s.cancel(s.sympify(v).subs(x[5],f)) for k,v in source.items()};vv[x[5]]=f;perm=(1,2,3,0) if eps==-1 else (2,1,3,0);P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;KK=lk*PP*Km;AA=S*A.subs(lam,vv[lam])*S.T;sc=s.cancel(2*AA[0,5]);assert s.cancel(2*AA[1,4]/sc-s.I)==0;assert s.cancel((KK*(C.subs(lam,vv[lam])+vv[g]*J)*KK.T/sc)[0,5]-s.I/8)==0
  BP=(S*B.subs(vv,simultaneous=True)*KK.T/sc).applyfunc(s.cancel);co=s.solve(list(B-BP),x,dict=True)[0];beta,b0,b5=co[x[1]],co[x[0]],co[x[5]];assert beta*b0*b5!=0
  # All pivots are units on f*(f-1)!=0; no hidden special value is excluded.
  K=s.QQ_I.frac_field(f);lin=UnitLinear(K,[f,f-1]);assert all(lin.isunit(K.from_sympy(v)) for v in [beta,b0,b5])
  T=s.diag(1,z*beta/b0,z,beta);TT=s.kronecker_product(T,T);ST=lu*TT*U;KT=lk*TT*Km;BN=(ST*BP*KT.T/s.det(T)).applyfunc(s.cancel);hp=s.cancel(co[x[12]]*beta/z);ej=-eps*eta;target={s.Symbol(k):s.sympify(v) for k,v in old[str(ej)].items()};BT=B.subs(target,simultaneous=True).subs(h,hp);G=s.groebner([z*z-b0*b5],z,domain=s.QQ_I.frac_field(f));assert all(G.reduce(num(v))[1]==0 for v in BN-BT)
  hsq=-eps*s.I*(f-1)/32;assert s.cancel((co[x[12]]*beta)**2/(b0*b5)-hsq)==0
  reports[str((eps,eta))]={'source_values':{str(k):str(v) for k,v in vv.items()},'permutation':perm,'diagonal':str(T),'z_squared':str(s.factor(b0*b5)),'J_eta':ej,'J_h':str(hp),'J_h_squared':str(hsq),'allowed_units':['f','f-1']}
  print('FULL J MATCH',eps,eta,flush=True)
 return reports

def main():
 report,specials=build();matches=identify(specials)
 for prior in ['imaginary_boundary','adjacent_shared_zero_corner']:
  assert json.loads(Path('certificates/cy_zero_commutators_four_simple_'+prior+'_complete_certificate.json').read_text())['status']=='PASS'
 out={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Entire x1=x4=1,x0=x3=0, arbitrary x2,x5, and its full monomial orbit','coverage':report,'J_identifications':matches,'classification':'Two L classes from the previous corner, plus J_eta,h for eta=+-1 and every nonzero h. J isomorphism iff eta same and h squared same; L iso iff (lambda,eta) same or (lambda^2,-eta).','surjectivity':'At eps=+1, f=1+32*i*h^2 excludes h^2=i/32; eps=-1 covers that value with f=2. Thus every h!=0 occurs with f*(f-1)!=0.','regularity':'All surviving objects identified by actual invertible monomial transformations with previously proved Koszul AS-regular L or J. No finite primal Hilbert match is used for regularity.','automorphisms':'L: identity Gm^2, three components; J: scalar Gm.','limitations':['x0 nonzero adjacent shared chart, full shared chart, CI(2,3),CI(2,4), global classification, independent audit and novelty remain incomplete.']}
 Path('certificates/cy_zero_commutators_four_simple_adjacent_shared_zero_first_complete_certificate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print('PASS: entire adjacent shared x0-zero chart, two L classes and full J families')

if __name__=='__main__':main()
