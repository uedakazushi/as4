"""All-star-singular, full-shared candidates with any rank-one vertex block.
Exact coverage and exclusion. Independent audit and all-rank-two remain open.
"""
from pathlib import Path
import json
from functools import lru_cache
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_full_shared_invertible_reduction import normal,POSITIONS
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit,unit_match
from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core,square_coordinate,numerator

def ordered_initial_elimination(equations,initial,lam,units,order):
 """Recheck a fixed pivot order directly against the original equations."""
 base={k:s.sympify(v) for k,v in initial.items()};eqs=list(dict.fromkeys(equations));trace=[]
 for variable in order:
  for index,equation in enumerate(eqs):
   residual=s.cancel(equation.subs(base,simultaneous=True));num,den=residual.as_numer_denom()
   if not num.has(variable):continue
   polynomial=s.Poly(num,variable)
   if polynomial.degree()!=1 or not isunit(polynomial.LC(),[lam,lam+1,*units]):continue
   assert isunit(den,[lam,lam+1,*units])
   value=s.cancel(-polynomial.TC()/polynomial.LC())
   base={k:s.cancel(v.subs(variable,value)) if v.has(variable) else v for k,v in base.items()};base[variable]=value
   trace.append({'variable':str(variable),'original_equation_index':index,'equation':str(residual),'unit_pivot':str(polynomial.LC()),'value':str(value)})
   print('rank1 ordered pivot',variable,flush=True);break
  else:raise AssertionError('Missing known-unit pivot for '+str(variable))
 rest=[]
 for index,equation in enumerate(eqs):
  residual=s.factor(s.cancel(equation.subs(base,simultaneous=True)))
  assert not residual.has(s.zoo,s.nan,s.oo,-s.oo)
  if residual!=0 and residual not in rest:rest.append(residual)
  print('rank1 ordered residual',index,flush=True)
 return base,rest,trace,None

def safe_elimination(equations,initial,lam,units,parent=None):
 """Stop before substituting into residual denominators if a known unit vanishes."""
 base={k:s.sympify(v) for k,v in initial.items()};trace=[];parent=parent or {};allowed=[lam,lam+1,*units]
 def full(vv):return {**{k:s.cancel(v.subs(vv,simultaneous=True)) for k,v in parent.items()},**vv}
 @lru_cache(maxsize=None)
 def pivot_unit(e):return isunit(e,allowed)
 def zero_unit(vv):
  values={**parent,**vv}
  for u in units:
   image=s.cancel(u.subs(values,simultaneous=True).subs(vv,simultaneous=True))
   if image==0:return {'unit':str(u),'image':'0'}
  return None
 def clean(es):
  out=[e for e in dict.fromkeys(s.factor(s.cancel(v)) for v in es) if e!=0]
  assert all(not e.has(s.zoo,s.nan,s.oo,-s.oo) for e in out)
  return out
 bad=zero_unit(base)
 if bad:return base,[],trace,bad
 eqs=clean(e.subs(base,simultaneous=True) for e in dict.fromkeys(equations))
 while True:
  choices=[]
  for e in eqs:
   for v in e.free_symbols-{lam}:
    p=s.Poly(numerator(e),v)
    if p.degree()==1 and pivot_unit(p.LC()):choices.append((s.count_ops(p.TC()),str(v),v,s.cancel(-p.TC()/p.LC()),e,p.LC()))
  if not choices:break
  _,_,v,val,eq,lc=min(choices,key=lambda item:item[:2]);trace.append({'variable':str(v),'equation':str(eq),'unit_pivot':str(lc),'value':str(val)})
  base={k:s.cancel(a.subs(v,val)) for k,a in base.items()};base[v]=val;bad=zero_unit(base)
  if bad:return base,eqs,trace,bad
  eqs=clean(e.subs(v,val) for e in eqs)
 return full(base),eqs,trace,None

def rank_one_charts(data):
 lam,x,g,U,Km,A,B,C,J,D,R=data;Y,Z,W=s.symbols('Y Z W');u,v=x[6],x[10];ini={x[i]:1 for i in range(6)};units=[x[i] for i in [6,7,10,12,16,17,18,19]];stars=[[0,3,4],[1,3,5],[2,4,5]];eq=s.Matrix([*D,*[B[I,I].det() for I in stars]])
 BB=B.subs(ini,simultaneous=True);assert s.expand(BB[stars[0],stars[0]].det()-((x[9]+u*u)*(x[14]+v*v)-(x[13]+u*v)**2))==0
 iz={**ini,x[9]:-u*u,x[13]:-u*v,x[14]:Z-v*v};bz,ez,tz,bad=safe_elimination(eq,iz,lam,units+[Z]);assert bad or any(isunit(e,[lam,lam+1]) for e in ez)
 report={'Yzero_Znonzero':{'unit_elimination':tz,'unit_contradiction':bad,'residuals':list(map(str,ez))},'Yzero_Zzero':'Both a,b blocks rank1; excluded by verifier246.'};print('rank1 Yzero branches excluded',flush=True)
 inn={**ini,x[9]:Y-u*u,x[13]:W-u*v,x[14]:W*W/Y-v*v};un=units+[Y,W-u*v];bn,en,tn,bad=ordered_initial_elimination(eq,inn,lam,[Y,v],[x[15],x[16],x[17],x[8],x[7],x[20],g]);assert bad is None
 bw,ew,tw,bad=safe_elimination(s.Matrix(en),{W:0},lam,un,parent=bn);assert bad is not None;report['Ynonzero_Wzero']={'unit_elimination':tw,'unit_contradiction':bad};print('rank1 Wzero stopped exactly at support contradiction',flush=True)
 bc,ec,tc,bad=safe_elimination(s.Matrix(en),{},lam,un+[W],parent=bn);assert bad is None
 report['Ynonzero_Wnonzero_elimination']={'initial':tn,'additional':tc}
 A1=v+x[12];A2=W*(lam**2*v+lam**2*u+2*lam*v+v)-Y*(2*lam**2*v+lam*v-lam*x[12]);B1=lam**2*x[11]+lam**2*u+lam*v+lam*x[11]+v;B2=2*W*(lam+1)**2*u-Y*lam**2*(v+u)-3*Y*lam*v+Y*lam*x[11]-2*Y*v+Y*x[11]
 unit_match(ec,A1*A2,[lam,lam+1,Y,W]);unit_match(ec,B1*B2,[lam,lam+1,Y,W]);branches={}
 for tag in ['00','01','10','11']:
  sub={x[12]:-v if tag[0]=='0' else (2*lam+1)*v-W*((lam+1)**2*v+lam**2*u)/(Y*lam),x[11]:-lam*u/(lam+1)-v/lam if tag[1]=='0' else (lam+2)*v+lam**2*u/(lam+1)-2*W*(lam+1)*u/Y}
  vv,es,tr,bad=safe_elimination(s.Matrix(ec),sub,lam,un+[W],parent=bc)
  if tag in ['00','11']:assert bad or any(isunit(e,[lam,lam+1]) for e in es)
  else:assert bad is None
  branches[tag]=(vv,es,tr,bad);report['four_'+tag]={'unit_elimination':tr,'unit_contradiction':bad,'constant_obstructions':[str(e) for e in es if not(e.free_symbols-{lam}) and isunit(e,[lam,lam+1])]}
 print('rank1 four-factor split checked',flush=True);return (Y,Z,W),branches,report

def cd_equivalence(data,xyz,source):
 lam,x,g,U,Km,A,B,C,J,D,R=data;Y,Z,W=xyz;vv,es,tr,bad=source;lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;P=s.eye(4)[:,[0,1,3,2]];PP=s.kronecker_product(P,P);S=lu*PP*U;K=lk*PP*Km;AA=S*A*S.T;sc=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/sc);BP=(S*B.subs(vv,simultaneous=True)*K.T/sc).applyfunc(s.cancel)
 assert lp==-lam-1;assert BP[0,1]==BP[0,2]==BP[1,2]==1
 co=[BP[i,j] for i,j in POSITIONS];bf=s.factor(lp**2*co[11]+lp**2*co[6]+lp*co[10]+lp*co[11]+co[10]);cf=s.factor((co[13]+co[6]*co[10])*(lp**2*co[10]+lp**2*co[6]+2*lp*co[10]+co[10])-(co[9]+co[6]**2)*(2*lp**2*co[10]+lp*co[10]-lp*co[12]));assert bf==cf==0
 assert s.cancel(co[9]+co[6]**2-W**2/Y)==s.cancel(co[13]+co[6]*co[10]-W)==0
 return {'permutation':[0,1,3,2],'lambda_prime':str(lp),'normalization':'identity','Yprime':'W^2/Y','Wprime':'W','four01_maps_to_four10':True}

def four10_reduction(data,xyz,source):
 lam,x,g,U,Km,A,B,C,J,D,R=data;Y,Z,W=xyz;vv,es,tr,bad=source;u=x[6];y,z,t,q=s.symbols('y z t q');sub={Y:u*u*y,W:u*u*z,x[10]:u*t};nums=square_coordinate([e.subs(sub,simultaneous=True) for e in es],u,q,[lam,lam+1,u,t,y,z]);allowed=[lam,lam+1,y,z,t,z-t]
 pivot=min([n for n in nums if s.degree(n,q)==1 and isunit(s.Poly(n,q).TC(),allowed)],key=s.count_ops);assert isunit(s.Poly(pivot,q).TC(),allowed)
 cores=[]
 for e in nums:
  h=core(s.resultant(pivot,e,q),allowed)
  if h!=0 and h not in cores:cores.append(h)
 F=2*lam**3*t*y-lam**3*t*z-lam**3*z-lam**2*t*z+lam**2*z+lam*t*z+t*z
 cofactors=[]
 for e in cores:
  quotient,remainder=s.div(e,F,y,z,t,lam)
  if remainder==0:cofactors.append(s.factor(quotient))
 assert len(cofactors)>=2
 P,Q=sorted(cofactors,key=s.count_ops)[:2]
 report={'ratio_substitution':{str(k):str(v) for k,v in sub.items()},'amplitude_pivot':str(pivot),'resultant_cores':list(map(str,cores)),'common_factor':str(F)}
 from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
 zero,rest,tr0=elimination(s.Matrix(cores+[F]),{},lam,extra_units=[t,y,z,z-t]);assert set(zero)=={y}
 amp=(lam+1)**2*t+lam**2;yv=z*(lam-1)*amp/(2*lam**3*t);assert s.cancel(zero[y]-yv)==0
 # y,z,t nonzero force lambda-1 and amp nonzero.
 aa=(lam-1)*z-2*lam*t;bb=(lam**2-1)*t-lam**2;dd=(lam+1)**3*t-lam**2*(lam-1)
 unit_match(rest,aa*bb*dd,[lam,lam+1,t,z,amp]);branches={}
 for tag in ['A','B','D']:
  ini={'A':{z:2*lam*t/(lam-1)},'B':{t:lam**2/(lam**2-1)},'D':{t:lam**2*(lam-1)/(lam+1)**3}}[tag]
  small,eqs,tr1=elimination(s.Matrix(rest),ini,lam,extra_units=[lam-1,z,t,amp]);entry={'substitution':{str(k):str(v) for k,v in small.items()},'residuals':list(map(str,eqs))}
  if tag=='B':unit_match(eqs,z-lam**2/(lam**2-1),[lam,lam+1,lam-1,z]);entry['contradiction']='z=t, hence x13=u^2(z-t)=0'
  elif tag=='D':
   zv=lam**2/(lam+1)**2;unit_match(eqs,z-zv,[lam,lam+1,z]);values={t:ini[t],z:zv};values[y]=s.factor(yv.subs(values,simultaneous=True));assert s.cancel(pivot.subs(values,simultaneous=True)-lam**4)==0;entry['contradiction']='Original amplitude equation becomes lambda^4=0'
  else:
   e=(lam+1)*(lam**2+1)*t-lam**2*(lam-1);unit_match(eqs,e**2,[lam,lam+1,lam-1,t]);values={t:lam**2*(lam-1)/((lam+1)*(lam**2+1)),z:2*lam**3/((lam+1)*(lam**2+1))};values[y]=s.factor(yv.subs(values,simultaneous=True));qv=-(lam+1)**2*(lam**2+1)**2/(64*lam**2)
   image=s.factor(pivot.subs(values,simultaneous=True));assert isunit(s.cancel(image/(q-qv)),[lam,lam+1,lam**2+1]);entry['forced_unit']='lambda^2+1, because e=0 and lambda^2(lambda-1) is a unit';entry['ratios']={str(k):str(v) for k,v in values.items()};entry['amplitude']=str(qv)
   full={k:s.cancel(v.subs(sub,simultaneous=True).subs(values,simultaneous=True)) for k,v in {**{v:v for v in [g,*x]},**vv}.items()};entry['boundary_identification']=identify_A(data,full,u)
  branches[tag]=entry
 report['Fzero']={'y_value':str(yv),'linear_trace':tr0,'branches':branches};print('rank1 four10 Fzero all three branches excluded',flush=True)
 nonzero,rest,tr1=elimination(s.Matrix(cores+[P,Q]),{},lam,extra_units=[t,y,z,z-t,F]);assert set(nonzero)=={z};image=s.factor(F.subs(nonzero,simultaneous=True));allowed2=[lam,lam+1,y,image];polys=[core(e,allowed2) for e in rest];sat=s.symbols('sat');GG=s.groebner(polys+[sat*lam*(lam+1)*y-1],sat,y,t,lam,domain=s.QQ,order='grevlex');assert GG.reduce(t)[1]==0
 report['Fnonzero']={'linear_trace':tr1,'nonzero_F_image':str(image),'polynomials':list(map(str,polys)),'saturated_groebner':list(map(str,GG)),'contradiction':'t=0 while x10=u*t is nonzero'};print('rank1 four10 Fnonzero excluded',flush=True);return report

def identify_A(data,full,u):
 lam,x,g,U,Km,A,B,C,J,D,R=data;lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T;P=s.eye(4)[:,[0,3,2,1]];T=s.diag(1,-1/(lam+1),-1/(lam+1),-1/(lam+1));PP=s.kronecker_product(T*P,T*P);S=lu*PP*U;K=lk*PP*Km;AA=S*A*S.T;scale=s.cancel(2*AA[0,5]);lp=s.cancel(2*AA[1,4]/scale);assert lp==-lam/(lam+1)
 for eta in [-1,1]:
  uv=eta*s.I*(lam+1)*(lam**2+1)/(8*lam);vals={k:s.cancel(v.subs(u,uv)) for k,v in full.items()};assert all(s.cancel(e.subs(vals,simultaneous=True))==0 for e in D)
  BB=B.subs(vals,simultaneous=True);CG=(C+g*J).subs(vals,simultaneous=True);target=B.subs(normal(lam,s.S.One,x,g,eta),simultaneous=True).subs(lam,lp)
  assert (S*BB*K.T/scale-target).applyfunc(s.cancel)==s.zeros(6);assert (K*CG*K.T/scale-C.subs(lam,lp)).applyfunc(s.cancel)==s.zeros(6)
 return {'permutation':[0,3,2,1],'diagonal':str(T),'lambda_prime':str(lp),'r_prime':1,'sign':'same eta','all_coefficients_and_Cg_match':True,'exclusion':'Verifier245'}

def main():
 data=setup();xyz,branches,report=rank_one_charts(data);report['cd_equivalence']=cd_equivalence(data,xyz,branches['01']);report['four10']=four10_reduction(data,xyz,branches['10'])
 root=Path(__file__).resolve().parents[1]
 for slug in ['full_shared_boundary_excluded','two_rank_one_blocks_excluded']:assert json.loads((root/'certificates'/('cy_zero_commutators_four_simple_'+slug+'_certificate.json')).read_text())['status']=='PASS'
 out={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'All12sharednonzero, all4vertexprincipalblocks singular, at least one rank1 block','coverage':report,'conclusion':'No algebra in the classification target. All possible candidates either contradict support/fullD or reduce to an excluded P r=1 boundary.','remaining':'All four vertex principal blocks rank2, plus earlier unresolved algebraic regularity and other global strata.','limitations':['Independent audit, novelty search and complete classification remain open.']}
 (root/'certificates/cy_zero_commutators_four_simple_singular_rank_one_excluded_certificate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print('PASS: all-star-singular full-shared rank-one stratum completely excluded')

if __name__=='__main__':main()
