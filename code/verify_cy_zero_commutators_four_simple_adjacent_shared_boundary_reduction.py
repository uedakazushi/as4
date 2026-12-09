"""Task242: complete candidate coverage, generic regularity and ordinary orbits.
All algebraic lambda regularity, independent audit and novelty remain open.
"""
from pathlib import Path
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from verify_cy_zero_commutators_four_simple_zero_fifth_open_complete import constant_filtration
from exact_multivariate_hilbert import FractionField,hilbert

def normals(lam,x,g,eta):
 q=lam+1; z=eta*s.I*q/4
 v={a:s.S.Zero for a in x};v.update({lam:lam,g:q/8,x[0]:1,x[1]:1,x[4]:1,x[2]:lam+2,x[5]:1/q,
 x[6]:lam*z/2,x[8]:-lam*z/2,x[7]:-z*(q*q+1)/2,
 x[11]:-eta*s.I*lam*(q*q+1)/(8*q),x[12]:-eta*s.I*lam**2/(8*q),x[15]:-eta*s.I*lam/(8*q),x[17]:eta*s.I*lam/(8*q),x[10]:eta*s.I*lam**2/(8*q),x[16]:eta*s.I*(q*q+1)/(8*q),
 x[18]:lam**2*(lam+2)/64,x[13]:-lam**2*(q*q+1)/64,x[19]:lam**2*(q*q+1)/(64*q*q),x[14]:-lam**3*(q*q+1)/(64*q*q),
 x[9]:-(lam**5+4*lam**4+9*lam**3+14*lam**2+12*lam+4)/64,x[20]:(lam**3+6*lam**2+8*lam+4)/(64*q*q)})
 return {k:s.cancel(vv) for k,vv in v.items()}

def exceptional(lam,x,g,z):
 u=(1-16*z*z)/(32*z);v={a:s.S.Zero for a in x}
 v.update({lam:-2,g:-s.Rational(1,8),x[0]:1,x[1]:1,x[4]:1,x[5]:-1,x[8]:z,x[11]:2*z,x[10]:2*z,x[12]:-2*z,x[15]:z,
 x[6]:u,x[7]:u,x[17]:u,x[16]:-u,x[13]:z*z-s.Rational(1,16),x[19]:-z*z+s.Rational(1,16),x[14]:-4*z*z,x[9]:-u*u,x[20]:-u*u})
 return {k:s.cancel(vv) for k,vv in v.items()}

class AtPoint(UnitLinear):
 """Only units of QQ(i)[lambda]_(lambda+1-i) may be inverted."""
 def isunit(self,v):
  if not v:return False
  if v in self.cache:return self.cache[v]
  ring=v.numer.ring;root=ring.domain.from_sympy(-1+s.I)
  answer=bool(v.numer.evaluate(ring.gens[0],root)) and bool(v.denom.evaluate(ring.gens[0],root))
  self.cache[v]=answer;return answer

def local_dual(R,lam):
 K=s.QQ_I.frac_field(lam);linear=AtPoint(K,[])
 E,_,orth=linear.quotient(DomainMatrix.from_Matrix(R.T).convert_to(K));ee=E.to_dod()
 rels=[[(i//4,i%4,ee.get(i,{}).get(j,K.zero)) for i in range(16) if ee.get(i,{}).get(j,K.zero)] for j in range(10)]
 dims=[1,4];bases={0:[()],1:[(i,) for i in range(4)]};hist={1:{i:{i:K.one} for i in range(4)}};reports=[]
 for n in range(2,6):
  data={}
  for pre in range(dims[n-2]):
   for j,rel in enumerate(rels):
    row={}
    for i,k,c in rel:
     for jj,val in hist[n-1].get(4*pre+i,{}).items():row[4*jj+k]=row.get(4*jj+k,K.zero)+c*val
    row={j:v for j,v in row.items() if v}
    if row:data[10*pre+j]=row
  M=DomainMatrix(data,(10*dims[n-2],4*dims[n-1]),K);C,free,rep=linear.quotient(M)
  hist[n]=C.to_dod();bases[n]=[bases[n-1][j//4]+(j%4,) for j in free];dims.append(len(free));reports.append(rep)
 assert dims==[1,4,6,4,1,0]
 def evaluate(word):
  out={0:K.one}
  for n,i in enumerate(word,1):
   new={}
   for j,c in out.items():
    for kk,v in hist[n].get(4*j+i,{}).items():new[kk]=new.get(kk,K.zero)+c*v
   out={j:v for j,v in new.items() if v}
  return out
 pairings=[]
 for n in [1,2,3]:
  M=s.Matrix([[K.to_sympy(evaluate(a+b).get(0,K.zero)) for b in bases[4-n]] for a in bases[n]])
  det=DomainMatrix.from_Matrix(M).convert_to(K).det();assert linear.isunit(det)
  pairings.append({'degrees':[n,4-n],'matrix':str(M),'determinant':str(s.factor(K.to_sympy(det)))})
 return {'ring':'QQ(i)[lambda] localized at lambda=-1+i','dimensions':dims,'orthogonal_relations':orth,'quotient_reports':reports,'Frobenius_pairings':pairings}

def ordinary_actions(data,T):
 lam,x,g,U,Km,A,B,C,J,D,R=data;lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
 records=[];shared=[1,3,4,6,7,10,12,13,16,17,18,19]
 for eta in [-1,1]:
  vv=T[eta];assert [j for j in shared if vv[x[j]]==0]==[3]
  # All other shared entries have roots only 0,-1,-2,-1+i,-1-i.
  allowed=lam*(lam+1)*(lam+2)*((lam+1)**2+1)
  for j in shared:
   if not vv[x[j]]:continue
   nn,dd=s.fraction(vv[x[j]])
   for f,e in s.factor_list(nn)[1]+s.factor_list(dd)[1]:assert s.rem(allowed,f,lam)==0
  for perm in [(0,1,2,3),(0,3,2,1)]:
   P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;Kp=lk*PP*Km;AA=S*A*S.T;scale=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/scale)
   gp=s.cancel((Kp*(C+vv[g]*J)*Kp.T/scale)[0,5]);BP=(S*B.subs(vv,simultaneous=True)*Kp.T/scale).applyfunc(s.cancel)
   co=s.solve(list(B-BP),x,dict=True)[0];alpha,beta,b0=co[x[4]],co[x[1]],co[x[0]];Td=s.diag(1,alpha,s.cancel(b0*alpha/beta),beta)
   TT=s.kronecker_product(Td,Td);St=lu*TT*U;Kt=lk*TT*Km;BN=(St*BP*Kt.T/s.det(Td)).applyfunc(s.cancel)
   target={k:s.cancel(v.subs(lam,lp)) for k,v in vv.items()};matches=[]
   for ep in [-1,1]:
    tv={k:s.cancel(v.subs(lam,lp)) for k,v in T[ep].items()}
    if all(s.cancel(e)==0 for e in BN-B.subs(tv,simultaneous=True)) and s.cancel(gp-tv[g])==0:matches.append(ep)
   assert matches==[eta];assert all(s.cancel(e)==0 for e in AA/scale-A.subs(lam,lp))
   assert all(s.cancel(e)==0 for e in Kp*(C+vv[g]*J)*Kp.T/scale-C.subs(lam,lp)-gp*J)
   records.append({'eta':eta,'permutation':perm,'lambda_prime':str(lp),'diagonal':str(Td),'matches':matches})
 return records

def special_matches(data,T,root):
 lam,x,g,U,Km,A,B,C,J,D,R=data;lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;zz,h=s.symbols('zz h')
 old=json.loads((root/'certificates/cy_zero_commutators_four_simple_imaginary_boundary_complete_certificate.json').read_text())['normal_coefficients'];records=[]
 for eta in [-1,1]:
  for eps in [-1,1]:
   vv={k:s.cancel(v.subs(lam,-1+eps*s.I)) for k,v in T[eta].items()};perm=(3,2,0,1) if eps==-1 else(3,1,0,2)
   P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;Kp=lk*PP*Km;AA=S*A.subs(lam,vv[lam])*S.T;scale=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/scale);assert lp==s.I
   BP=(S*B.subs(vv,simultaneous=True)*Kp.T/scale).applyfunc(s.cancel);co=s.solve(list(B-BP),x,dict=True)[0];beta,b0,b5=co[x[1]],co[x[0]],co[x[5]]
   Td=s.diag(1,zz*beta/b0,zz,beta);TT=s.kronecker_product(Td,Td);St=lu*TT*U;Kt=lk*TT*Km;BN=(St*BP*Kt.T/s.det(Td)).applyfunc(s.cancel)
   targetco=s.solve(list(B-BN),x,dict=True)[0];hp=s.cancel(targetco[x[12]]);assert s.cancel(hp*hp*zz*zz/(b0*b5))==s.Rational(1,32)
   target={s.Symbol(k):s.sympify(v) for k,v in old[str(eta)].items()};BT=B.subs(target,simultaneous=True).subs(h,hp);G=s.groebner([zz*zz-b0*b5],zz,domain=s.QQ_I)
   assert all(G.reduce(s.together(e).as_numer_denom()[0])[1]==0 for e in BN-BT)
   assert all(s.cancel(e)==0 for e in AA/scale-A.subs(lam,s.I))
   assert all(s.cancel(e)==0 for e in Kp*(C.subs(lam,vv[lam])+vv[g]*J)*Kp.T/scale-C.subs(lam,s.I)-s.I*J/8)
   assert sum(vv[x[j]]!=0 for j in [1,3,4,6,7,10,12,13,16,17,18,19])==7
   records.append({'eta':eta,'eps':eps,'permutation':perm,'diagonal':str(Td),'z_square':str(s.cancel(b0*b5)),'h':str(hp),'h_square':'1/32'})
 return records

def coverage(data,T,S):
 from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
 lam,x,g,U,Km,A,B,C,J,D,R=data;q,z,a,t,r,aa,bb,sat=s.symbols('q zeta alpha tau rho A0 B0 sat');u,c,b,w,v=x[6],x[8],x[11],x[7],x[13]
 ini={x[0]:1,x[1]:1,x[3]:0,x[4]:1,x[2]:q+1,x[5]:1/q,w:u+q*(c-z)}
 first,es,tr=elimination(D,ini,lam,[q,z,u,c,b,v],extra_units=[q])
 sub,es,tr2=elimination(s.Matrix(es),{},lam,[q,z,u,c,b],extra_units=[q])
 K=s.QQ_I.frac_field(lam,q,z);linear=UnitLinear(K,[lam,lam+1,q,z])
 def has_unit(eqs,target):
  for e in eqs:
   ratio=s.cancel(e/target)
   if ratio and not(ratio.free_symbols-{lam,q,z}) and linear.isunit(K.from_sympy(ratio)):return str(ratio)
  raise AssertionError(('missing unit factor',target))
 zero=has_unit([s.cancel(e.subs(z,0)) for e in es],1)
 bv=lam*c/(lam+1)+lam*u/(q*(lam+1))-lam*(2*lam+3)*z/(2*(lam+1)**2)-lam/(32*z)
 bp=has_unit(es,b-bv);print('boundary zeta zero excluded and b pivot verified',flush=True)
 ini[b]=bv;base,es,tr3=elimination(D,ini,lam,[q,z,u,c],extra_units=[q,z])
 split=(q+(lam+1)**2)*(16*z*z+(lam+1)**2);splitunit=has_unit(es,split)
 report={'initial_unit_elimination':tr+tr2,'zero_zeta_unit':zero,'b_value':str(bv),'b_pivot_unit':bp,'final_unit_elimination':tr3,'base':{str(k):str(v) for k,v in base.items()},'residuals':list(map(str,es)),'split_factor':str(split),'split_unit':splitunit}
 # T+, with T- obtained by conjugating all equations over QQ.
 tp={z:s.I*(lam+1)/4,c:s.I*(lam+1)*a/4,u:q*s.I*(t-a+s.Rational(1,2))/4}
 te=[s.factor(s.cancel(e.subs(tp,simultaneous=True))) for e in es]
 tm={k:-v for k,v in tp.items()};minus=[s.factor(s.cancel(e.subs(tm,simultaneous=True))) for e in es]
 assert all(s.cancel(em-ep.xreplace({s.I:-s.I}))==0 for ep,em in zip(te,minus))
 def groeb(eqs,ss,units,variables,domain=s.QQ):
  pol=[s.together(s.cancel(e.subs(ss,simultaneous=True))).as_numer_denom()[0] for e in eqs]
  return s.groebner(pol+[sat*units.subs(ss,simultaneous=True)-1],sat,*variables,domain=domain)
 tg={};tunits=q*lam*(lam+1)
 for name,tv in [('plus',s.Rational(1,2)),('minus',-s.Rational(1,2)),('lambda',lam+s.Rational(1,2))]:
  G=groeb([e/s.I for e in te],{t:tv},tunits,[a,q,lam]);tg[name]=list(map(str,G))
  target=s.groebner([a+lam/2,q-lam-1,sat*tunits-1],sat,a,q,lam,domain=s.QQ) if name=='minus' else s.groebner([1],sat,a,q,lam,domain=s.QQ)
  assert G==target
 def core(eqs,factor,var,lead,units):
  # Normalize the quadratic cofactor without introducing additional exceptional roots.
  for e in eqs:
   if not e:continue
   numerator=s.together(e).as_numer_denom()[0]
   if s.rem(numerator,factor,var)!=0:continue
   quotient=s.cancel(e/factor)
   try:poly=s.Poly(quotient,a)
   except s.PolynomialError:continue
   if poly.degree()!=2:continue
   out=s.factor(s.cancel(quotient*lead/poly.LC()));ratio=s.cancel(e/(factor*out))
   if ratio.free_symbols-set(units):continue
   field=s.QQ_I.frac_field(*units);ul=UnitLinear(field,[lam,lam+1,q,z,r])
   if not ul.isunit(field.from_sympy(ratio)):continue
   return out
  raise AssertionError(('missing quadratic core',factor))
 f1=core(te,2*t-1,t,8*lam*(q+1-lam**2),[lam,q]);f4=core(te,2*t+1,t,8*lam*(q-(lam+1)**2),[lam,q])
 assert s.cancel(f1-f4-4*(a+lam)*(lam+1)*(4*a*lam-2*lam+2*t+1))==0
 factors=(2*t-1)*(2*t+1)*(2*lam-2*t+1)
 for name,ss,variables in [('a',{a:-lam},[q,t,lam]),('t',{t:lam-s.Rational(1,2)-2*a*lam},[q,a,lam])]:
  G=groeb([e/s.I for e in te],ss,tunits*factors,variables);assert list(G)==[1];tg['generic_'+name]=['1']
 report['T_saturated_bases']=tg;report['T_core_difference']=str(s.factor(f1-f4));print('T all branches covered',flush=True)
 # S: q=-(lambda+1)^2; rho=16*zeta^2/(lambda+1)^2 is nonzero.
 sp={q:-(lam+1)**2,c:z*a,u:-(lam+1)*z*(t-a+s.Rational(1,2))};se=[s.cancel(e.subs(sp,simultaneous=True)) for e in es]
 domain=s.QQ.frac_field(lam,r,aa,bb);new=[];polys=[]
 for e in se:
  e=s.cancel(e.subs({a:aa/r,t:bb/r},simultaneous=True));nn,dd=s.fraction(e);quadratic=z*z-r*(lam+1)**2/16
  nn=s.rem(nn,quadratic,z,domain=domain);dd=s.rem(dd,quadratic,z,domain=domain);assert dd!=0;e=s.factor(s.cancel(nn/dd));new.append(e)
  if e:
   poly=s.Poly(s.together(e).as_numer_denom()[0],z);assert len(poly.terms())==1;polys.append(poly.LC())
 sg={};sunits=lam*(lam+1)*r
 for name,bv0 in [('minus',-s.Rational(1,2)),('plus',s.Rational(1,2)),('lambda',-lam-s.Rational(1,2))]:
  G=groeb(polys,{bb:bv0},sunits,[aa,r,lam]);sg[name]=list(map(str,G))
  target=s.groebner([lam+2,(aa-r)*(r-1),aa*aa-2*aa-r*r+2*r,sat*sunits-1],sat,aa,r,lam,domain=s.QQ) if name=='plus' else s.groebner([1],sat,aa,r,lam,domain=s.QQ)
  assert G==target
 # Reuse the cofactor finder after renaming A0 to alpha.
 ne=[e.subs(aa,a) for e in new]
 f1=core(ne,2*bb+1,bb,16*lam**2,[lam,r,z]);f4=core(ne,2*bb-1,bb,16*lam,[lam,r,z]);f6=core(ne,2*bb+2*lam+1,bb,16*lam**2,[lam,r,z])
 e1=s.expand(f1-lam*f4);e2=s.cancel((f1-f6)/lam);result=s.factor(s.resultant(e1,e2,a))
 target=4*lam*(lam+1)*(2*bb-2*lam*r-1)*(2*bb+2*lam*r-1)*(6*bb-5*lam*r+lam-10*r-1);assert s.expand(result-target)==0
 factors=(2*bb-1)*(2*bb+1)*(2*bb+2*lam+1)
 for name,bv0 in [('p',lam*r+s.Rational(1,2)),('m',-lam*r+s.Rational(1,2)),('s',(5*lam*r-lam+10*r+1)/6)]:
  G=groeb(polys,{bb:bv0},sunits*factors,[aa,r,lam]);assert list(G)==[1];sg['generic_'+name]=['1']
 report['S_saturated_bases']=sg;report['S_resultant']=str(result);report['S_scaled_residuals']=list(map(str,new));print('S all branches covered',flush=True)
 # Recover the entire solved coefficient vectors, not just the displayed factors.
 for eta in [-1,1]:
  ss={q:lam+1,z:eta*s.I*(lam+1)/4,c:-eta*s.I*lam*(lam+1)/8,u:eta*s.I*lam*(lam+1)/8}
  vv={k:s.cancel(s.sympify(v).subs(ss,simultaneous=True)) for k,v in base.items()};vv.update({c:ss[c],u:ss[u]})
  assert all(s.cancel(vv[k]-T[eta][k])==0 for k in [g,*x])
 ss={lam:-2,q:-1,c:z,u:(1-16*z*z)/(32*z)};vv={k:s.cancel(s.sympify(v).subs(ss,simultaneous=True)) for k,v in base.items()};vv.update({c:z,u:ss[u]})
 assert all(s.cancel(vv[k]-S[k])==0 for k in [g,*x])
 return report

def main():
 root=Path(__file__).resolve().parents[1];data=setup();lam,x,g,U,Km,A,B,C,J,D,R=data;z=s.symbols('zeta')
 T={eta:normals(lam,x,g,eta) for eta in [-1,1]};S=exceptional(lam,x,g,z)
 covered=coverage(data,T,S)
 for vv in [T[-1],T[1],S]:assert all(s.cancel(e.subs(vv,simultaneous=True))==0 for e in D)
 for eta in [-1,1]:assert all(s.cancel(T[eta][v].subs(lam,-2)-S[v].subs(z,-eta*s.I/4))==0 for v in [lam,g,*x])
 print('FULL D and intersection PASS',flush=True)
 RR=R.subs(S,simultaneous=True).applyfunc(s.cancel);K=FractionField([z]);rels=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];dims,_=hilbert(rels,K,4);assert dims==[1,4,10,20,37]
 print('S Hilbert exclusion PASS',flush=True)
 actions=ordinary_actions(data,T);matches=special_matches(data,T,root);print('ordinary actions and special J identification PASS',flush=True)
 RT=R.subs(T[1],simultaneous=True).applyfunc(s.cancel);RR=RT.subs(lam,-1+s.I).applyfunc(lambda e:s.expand(s.simplify(e)))
 edges={1:(0,1,0),2:(0,2,1),4:(0,4,2),8:(0,8,3),5:(1,12,2),6:(2,5,2),10:(8,6,1),12:(4,10,3),14:(6,14,3),15:(14,15,0)}
 special=constant_filtration(RR,s.QQ_I,edges);special['ring']='QQ(i)';print('special Koszul fiber PASS',flush=True)
 local=local_dual(RT,lam);print('local finite free Frobenius dual PASS',flush=True)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete T/S candidate coverage, S exclusion, T generic regularity and ordinary orbits','coverage':covered,'T_normals':{str(e):{str(k):str(v) for k,v in vv.items()} for e,vv in T.items()},'S_normal':{str(k):str(v) for k,v in S.items()},'S_Hilbert':dims,'T_actions':actions,'T_special_J':matches,'T_special_Koszul':special,'T_local_dual':local,'limitations':['All algebraic lambda regularity unresolved.','Full shared chart and global classification incomplete.','Independent audit and novelty search pending.']}
 (root/'certificates/cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: full boundary candidate coverage, S exclusion, T generic Koszul regularity and all ordinary isomorphisms; all algebraic lambda regularity remains open.')

if __name__=='__main__':main()
