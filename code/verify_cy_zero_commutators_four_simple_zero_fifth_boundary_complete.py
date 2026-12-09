"""Four-simple x5=0 determinant boundary. Independent audit and novelty pending."""
from pathlib import Path
import json,itertools
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
from verify_cy_zero_commutators_four_simple_zero_fifth_open_complete import constant_filtration,actions,normals
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from exact_multivariate_hilbert import FractionField,hilbert

def zero_normal(eta=1,r=0):
 lam,x,g,*_=setup();return {**dict.fromkeys(x,0),lam:1,g:s.Rational(1,8),x[0]:1,x[1]:1,x[2]:1,x[9]:r,x[10]:eta*s.I/8,x[11]:-eta*s.I/8,x[15]:-eta*s.I/8,x[16]:eta*s.I/8,x[14]:s.Rational(1,64),x[19]:s.Rational(1,64),x[20]:s.Rational(1,64)}

def numerator(e):return s.together(e).as_numer_denom()[0]

def coverage():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();ini={x[0]:1,x[1]:1,x[2]:1,x[3]:0,x[4]:0,x[5]:0};_,eu,tu=elimination(D,{**ini,x[17]:1},lam);K=s.QQ.frac_field(lam);lin=UnitLinear(K,[lam,lam+1]);assert any(not(e.free_symbols-{lam}) and lin.isunit(K.from_sympy(e)) for e in eu if e)
 retain=[x[j] for j in [10,11,13,14,6,7,8,9]];base,eqs,tz=elimination(D,{**ini,x[17]:0},lam,retain);q,b,c,k=x[10],x[11],x[8],x[14];coupling={x[6],x[7],x[13],x[9]};small=[numerator(e) for e in eqs if not(e.free_symbols & coupling)];sat=s.symbols('sat');split=(k+q*q)*(lam*q+lam*c+q);ratios=[s.cancel(e/split) for e in eqs if e];assert any(not(v.free_symbols-{lam}) and lin.isunit(K.from_sympy(v)) for v in ratios)
 GA=s.groebner([f.subs(k,-q*q) for f in small]+[sat*lam*(lam+1)-1],sat,c,b,q,lam,domain=s.QQ);PA=[q*(-2*lam+192*q*q+5)*(4*(lam-1)*q-lam)*(4*(lam-1)*q+lam),q*(lam-1)*(2*lam-1)*(4*(lam-1)*q-lam)*(4*(lam-1)*q+lam)];assert all(GA.reduce(f)[1]==0 for f in PA)
 GB=s.groebner([numerator(f.subs(c,-(lam+1)*q/lam)) for f in small]+[sat*lam*(lam+1)-1],sat,k,b,q,lam,domain=s.QQ);PB=[(16*q*q-lam*lam)*(lam-2),(16*q*q-lam*lam)*(3*lam*lam+48*q*q-8)];assert all(GB.reduce(f)[1]==0 for f in PB)
 # The base-coefficient equations are compared as localized ideals. This does
 # not discard roots of any additional parameter polynomial.
 branchdata={};base_checks={}
 for eta in [-1,1]:
  qq=eta*lam/(4*(lam-1))
  cases={
   'Ap':{q:qq,b:eta*lam**2/(4*(lam-1)),c:eta*(lam+1)/4,k:-qq*qq},
   'Am':{q:qq,b:-eta*lam**2/(4*(lam-1)),c:-eta*(lam**2+1)/(4*(lam-1)),k:-qq*qq},
   'Az':{q:0,b:eta*lam/4,c:eta*(lam+1)/4,k:0},
   'B':{q:eta*lam/4,b:0,c:-eta*(lam+1)/4,k:0},
   'A1':{lam:1,q:eta*s.I/8,b:-eta*s.I/8,c:0,k:s.Rational(1,64)},
   'Ah':{lam:s.Rational(1,2),q:eta*s.sqrt(3)*s.I/12,b:-eta*s.sqrt(3)*s.I/24,c:-eta*s.sqrt(3)*s.I/8,k:s.Rational(1,48)},
   'Bh':{lam:2,q:eta*s.sqrt(3)*s.I/6,b:-eta*s.sqrt(3)*s.I/3,c:-eta*s.sqrt(3)*s.I/4,k:-s.Rational(1,6)}}
  # A generic: retain b,c and lambda in the polynomial localization.
  sub={q:qq,k:-qq*qq};factors=lam*(lam+1)*(lam-1);es=[numerator(f.subs(sub,simultaneous=True)) for f in small];target=[4*(lam-1)*(c-b)+eta,16*(lam-1)**2*b*b-lam**4];vs=(sat,c,b,lam);GG=s.groebner(es+[sat*factors-1],*vs,domain=s.QQ);TT=s.groebner(target+[sat*factors-1],*vs,domain=s.QQ);assert GG==TT
  # A zero q: b,c are forced even at special lambda.
  es=[f.subs({q:0,k:0}) for f in small];target=[lam*c-(lam+1)*b,16*b*b-lam*lam];GG0=s.groebner(es+[sat*lam*(lam+1)-1],sat,c,b,lam,domain=s.QQ);assert GG0==s.groebner(target+[sat*lam*(lam+1)-1],sat,c,b,lam,domain=s.QQ)
  # B generic: b=k=0, with no further exceptional lambda.
  sub={q:eta*lam/4,c:-eta*(lam+1)/4};es=[numerator(f.subs(sub,simultaneous=True)) for f in small];GG1=s.groebner(es+[sat*lam*(lam+1)-1],sat,k,b,lam,domain=s.QQ);assert GG1==s.groebner([k,b,sat*lam*(lam+1)-1],sat,k,b,lam,domain=s.QQ)
  for name,sub in cases.items():
   assert all(s.simplify(f.subs(sub,simultaneous=True))==0 for f in small)
   es=[s.cancel(e.subs(sub,simultaneous=True)) for e in eqs];branchdata[(name,eta)]=(sub,es)
  base_checks[str(eta)]={'A_generic':list(map(str,GG)),'A_zero':list(map(str,GG0)),'B_generic':list(map(str,GG1))}
 # Exceptional base fibers: after the forced q value, b,c,k are unique.
 for name in ['A1','Ah','Bh']:
  sub,_=branchdata[(name,1)];known={lam:sub[lam],q:sub[q]};
  if name!='Bh':known[k]=-sub[q]**2
  if name=='Bh':known[c]=-(sub[lam]+1)*sub[q]/sub[lam]
  vars0=[v for v in [k,c,b] if v not in known];field=s.QQ_I if name=='A1' else s.QQ.algebraic_field(s.sqrt(3)*s.I);es=[s.simplify(f.subs(known,simultaneous=True)) for f in small];GG=s.groebner(es,*vars0,domain=field);TT=s.groebner([v-sub[v] for v in vars0],*vars0,domain=field);assert GG==TT
  base_checks[name]=list(map(str,GG))
 return base,eqs,branchdata,{'nonzero_x17_elimination':tu,'nonzero_x17_contradiction':list(map(str,eu)),'zero_x17_elimination':tz,'A_groebner_basis':list(map(str,GA)),'B_groebner_basis':list(map(str,GB)),'A_split_memberships':list(map(str,PA)),'B_split_memberships':list(map(str,PB)),'localized_base_equalities':base_checks}

def make_values(base,sub):return {**{k:s.cancel(s.sympify(v).subs(sub,simultaneous=True)) for k,v in base.items()},**sub}

def rational_hilbert(R,vals,variables,last):
 RR=R.subs(vals,simultaneous=True).applyfunc(s.cancel);K=FractionField(variables);relations=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];return hilbert(relations,K,last)

def algebraic_hilbert(R,vals,lam,polynomial,root,last):
 assert s.minpoly(root,lam)==polynomial
 K=s.QQ.algebraic_field(root);a=K.unit;RR=R.subs(vals,simultaneous=True).applyfunc(s.cancel)
 def cv(e):
  n,d=s.cancel(e).as_numer_denom()
  def at(poly):return sum((K.convert(co)*a**m[0] for m,co in s.Poly(poly,lam,domain=s.QQ).terms()),K.zero)
  return at(n)/at(d)
 relations=[[(i//4,i%4,cv(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];return hilbert(relations,K,last)

def coupling_and_exclusions(base,branches):
 lam,x,g,U,Km,A,B,C,J,D,R=setup();u,v=s.symbols('u v');reports={};good={};K=s.QQ.frac_field(lam);units=UnitLinear(K,[lam,lam+1,lam-1])
 for eta in [-1,1]:
  for name in ['Am','Ap','Az','B']:
   sub,es=branches[(name,eta)];lins=[e for e in es if s.Poly(e,x[6],x[7],x[13],x[9]).total_degree()==1];M=s.linear_eq_to_matrix(lins,[x[6],x[7],x[13]])[0]
   if name=='Am':
    assert M.rank()==1;ker=s.Matrix([-u/lam,u,v]);assert (M*ker).applyfunc(s.cancel)==s.zeros(M.rows,1)
    assert any(units.isunit(K.from_sympy(e)) for e in M if e);cp={x[6]:-u/lam,x[7]:u,x[13]:v,x[9]:-eta*4*u*v*(lam-1)/lam**2};left=[s.cancel(e.subs({x[6]:-u/lam,x[7]:u,x[13]:v},simultaneous=True)) for e in es]
    assert any(units.isunit(K.from_sympy(s.diff(e,x[9]))) for e in left if e)
   else:
    expected={'Ap':lam**4+1,'Az':(2*lam+1)**2,'B':(lam+2)**2}[name];assert M.shape==(3,3);det=s.factor(M.det());assert units.isunit(K.from_sympy(det/expected));cp={x[6]:0,x[7]:0,x[13]:0,x[9]:0};left=[s.cancel(e.subs({x[6]:0,x[7]:0,x[13]:0},simultaneous=True)) for e in es];extra=lam**2+1 if name=='Ap' else 1
    assert any(units.isunit(K.from_sympy(s.diff(e,x[9])/extra)) for e in left if e)
   vals=make_values(base,{**sub,**cp});assert all(s.cancel(e.subs(vals,simultaneous=True))==0 for e in D);dims,rep=rational_hilbert(R,vals,[lam,u,v],4 if name in ['Am','Ap'] else 3);expected=[1,4,10,20,37] if name in ['Am','Ap'] else [1,4,10,21];assert dims==expected
   reports[name+str(eta)]={'linear_matrix':str(M),'generic_normal':{str(k):str(val) for k,val in vals.items()},'dimensions':dims,'ranks':rep,'special_linear_factor':'none; rank one' if name=='Am' else str({'Ap':lam**4+1,'Az':(2*lam+1)**2,'B':(lam+2)**2}[name])}
   if name=='Am':continue
   # Every exceptional linear fiber has a one-dimensional kernel; the diagonal
   # torus normalizes its nonzero coordinate to 1. Its zero point is already
   # excluded by specialization of the generic family.
   if name=='Ap':
    minpoly=lam**4+1;root=s.sqrt(2)*(1+s.I)/2;vec=s.Matrix([1,lam**2,-eta*lam/(4*(lam-1))]);cp8={x[6]:u,x[7]:lam**2*u,x[13]:-eta*lam*u/(4*(lam-1)),x[9]:-u*u};KS=s.QQ.algebraic_field(root)
    def cv(e):
     n,d=s.cancel(e).as_numer_denom()
     def at(p):return sum((KS.convert(c)*KS.unit**m[0] for m,c in s.Poly(p,lam,domain=s.QQ).terms()),KS.zero)
     return at(n)/at(d)
    assert all(cv(e)==KS.zero for e in M*vec);mm=s.polys.matrices.DomainMatrix({i:{j:cv(M[i,j]) for j in range(M.cols) if M[i,j]} for i in range(M.rows)},M.shape,KS);assert mm.rank()==2
    va=make_values(base,{**sub,**cp8});assert all(s.rem(numerator(s.cancel(e.subs(va,simultaneous=True))),minpoly,lam)==0 for e in D)
    assert any(cv(s.diff(e,x[9]))!=KS.zero for e in es if e.has(x[9]));v8={k:s.sympify(val).subs(u,1) for k,val in va.items()};ds,rp=algebraic_hilbert(R,v8,lam,minpoly,root,5);assert ds==[1,4,10,20,35,59];reports['Ap8'+str(eta)]={'minimal_polynomial':str(minpoly),'nonzero_kernel_normal':{str(k):str(val) for k,val in v8.items()},'dimensions':ds,'ranks':rp}
    # lambda^2+1=0 has zero linear kernel but a free x9. r!=0 ->1.
    vi=make_values(base,{**sub,x[6]:0,x[7]:0,x[13]:0,x[9]:1});assert all(s.rem(numerator(s.cancel(e.subs(vi,simultaneous=True))),lam**2+1,lam)==0 for e in D);ds,rp=algebraic_hilbert(R,vi,lam,lam**2+1,s.I,5);assert ds==[1,4,10,20,35,58];reports['Api'+str(eta)]={'minimal_polynomial':'lam^2+1','dimensions':ds,'ranks':rp}
   else:
    ll=-s.Rational(1,2) if name=='Az' else s.Integer(-2);vec=s.Matrix([1,0,0] if name=='Az' else [0,1,eta/s.Integer(2)]);ML=M.subs(lam,ll);assert ML.rank()==2 and ML*vec==s.zeros(3,1);cp0={x[6]:vec[0],x[7]:vec[1],x[13]:vec[2],x[9]:-1 if name=='Az' else 1};vv={k:s.cancel(s.sympify(val).subs(lam,ll)) for k,val in make_values(base,{**sub,**cp0}).items()};vv[lam]=ll;assert all(s.cancel(e.subs(vv,simultaneous=True))==0 for e in D);assert any(s.diff(e,x[9]).subs(lam,ll)!=0 for e in es if e.has(x[9]));ds,rp=rational_hilbert(R,vv,[u],3);assert ds==[1,4,10,21];reports[name+'special'+str(eta)]={'lambda':str(ll),'dimensions':ds,'ranks':rp}
  # The remaining base fibers have full-rank linear equations.
  for name in ['A1','Ah','Bh']:
   sub,es=branches[(name,eta)];lins=[e for e in es if s.Poly(e,x[6],x[7],x[13],x[9]).total_degree()==1 and not e.has(x[9])];M=s.linear_eq_to_matrix(lins,[x[6],x[7],x[13]])[0];assert M.rank()==3;cp={x[6]:0,x[7]:0,x[13]:0};rr=s.symbols('r') if name=='A1' else s.S.Zero;cp[x[9]]=rr;vv=make_values(base,{**sub,**cp});assert all(s.simplify(e.subs(vv,simultaneous=True))==0 for e in D)
   if name=='A1':assert all(s.simplify(vv[k]-val)==0 for k,val in zero_normal(eta,rr).items())
   else:assert any(s.diff(e,x[9])!=0 for e in es if e.has(x[9]))
   good[(name,eta)]=vv
 return reports,good

def main():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();base,eqs,branches,cover=coverage();print('BASE COVERAGE PASS',flush=True);bad,good=coupling_and_exclusions(base,branches);print('ALL COUPLING FIBERS AND EXCLUSIONS PASS',flush=True)
 vv=zero_normal();RR=R.subs(vv,simultaneous=True).applyfunc(s.expand);reg=constant_filtration(RR,s.QQ_I,{2:(0,2,1),6:(2,6,2),7:(6,7,0),15:(7,15,3)});reg['ring']='QQ(i), exact constants';print('NEW ZERO FIBER REGULAR',flush=True)
 # Explicit R_1^+ -> T_1^+; conjugation gives the negative sign.
 old=json.loads(Path('certificates/cy_zero_commutators_four_simple_general_boundary_complete_certificate.json').read_text())['structure']['candidate'];rv={s.Symbol(k):s.sympify(val).subs(lam,1) for k,val in old.items()};rv[lam]=1;P=s.diag(1,s.Rational(1,8),s.I,s.I/8)*s.eye(4)[:,(1,0,3,2)];lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;PP=s.kronecker_product(P,P);S=lu*PP*U;KK=lk*PP*Km;scale=2*(S*A.subs(lam,1)*S.T)[0,5];actual=(S*B.subs(rv,simultaneous=True)*KK.T/scale).applyfunc(s.cancel);assert actual==B.subs(zero_normal(1,1),simultaneous=True)
 # The four N fibers are exactly rows of its previously certified full action.
 _,nv=normals();nrows=actions(nv);matches={}
 for key,values in good.items():
  if key[0]=='A1':continue
  selected=[]
  for row in nrows:
   if 'coefficients' not in row or s.sympify(row['lambda_prime'])!=values[lam] or s.sympify(row['g_prime'])!=values[g]:continue
   co={s.Symbol(k):s.sympify(val) for k,val in row['coefficients'].items()}
   if all(s.simplify(co[k]-val)==0 for k,val in values.items() if k not in [lam,g]):selected.append(row['permutation'])
  assert selected;matches[str(key)]=selected
 cr=actions(vv);same=[];opposite=[]
 for row in cr:
  if 'coefficients' not in row:continue
  co={s.Symbol(k):s.sympify(val) for k,val in row['coefficients'].items()}
  for eta,out in [(1,same),(-1,opposite)]:
   if row['lambda_prime']=='1' and row['g_prime']=='1/8' and all(s.simplify(co[k]-val)==0 for k,val in zero_normal(eta).items() if k not in [lam,g]):out.append(row['permutation'])
 assert len(same)==len(opposite)==4;assert set(same)=={(0,1,2,3),(0,2,1,3),(3,1,2,0),(3,2,1,0)}
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Full normalized x0=x1=x2=1,x3=x4=x5=0 and its monomial orbit.','coverage':cover,'coupling_and_exclusions':bad,'good_fibers':{str(key):{str(k):str(val) for k,val in values.items()} for key,values in good.items()},'new_regular_class':{str(k):str(val) for k,val in vv.items()},'new_class_regularity':reg,'R1_to_nonzero_r':str(P),'N_matches':matches,'new_class_all_actions':cr,'new_class_automorphisms':'u diag(1,z beta/b0,z,beta)P_sigma with sigma=id,bc,ad,adbc and u,z!=0. Identity Gm^2, four components.','complete_list':'One new class C, plus previously classified R_1^+, R_1^-, N. All four pairwise nonisomorphic.','separation':'C has four nonzero diagonal coefficients versus five for R1; N lambda orbit differs; other previous charts have different shared-support counts.','limitations':['Other shared charts, CI(2,3),CI(2,4), independent audit, novelty and global classification incomplete.']}
 Path('certificates/cy_zero_commutators_four_simple_zero_fifth_boundary_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: entire zero-fifth determinant boundary, four classes and complete exclusion')
if __name__=='__main__':main()
