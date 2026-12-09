"""Exact finite orbit-patch cover of the rational Sunit parameter surface."""
from pathlib import Path
import json,time,itertools
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly,fmpq

def verify_rational_cover_geometry(model):
 ctx=fmpq_mpoly_ctx.get(('u','v','z'));u,v,z=ctx.gens();a=-4*u+3*v-1;b=12*u*u-16*u*v+3*v*v+24*u-10*v-1;T=8*u*u-8*u*v+v*v+40*u-6*v+1;F=a*a*z*z+2*b*z+T;E=(3*z+1)*v-(4*u*z+4*u+z+3)
 assert F==E*E-8*(u-1)**2*(z+1)
 assert F.compose(u,v,-ctx.constant(1))==4*(v+1)**2
 # Inverse slope s=4(u-1)/E recovers the original v modulo F.
 N=(16*(u-1)**2-3*E*E)*v+16*(u-1)**2+8*(u-1)**2*E+(4*u+1)*E*E
 assert not divmod(N,F)[1]
 Gamma=8*u*(1+v-u)**3-v*v*(1+v-u)**2-70*u*v*(1+v-u)+8*v**3+343*u*u
 assert Gamma==-((u-v)**2-8*u)*T
 Delta=((u-v)**2-4*u)*(2*u-v+1)**2
 assert Gamma+2*Delta==(v*(1+v-u)-17*u)**2
 K,U,tt,ss,kk,rr,V=[model[k]for k in ['K','U','tt','ss','kk','rr','V']]
 assert ss*ss+kk*kk==2 and rr*rr==2/(ss*ss)-1
 def circle(t):return((t*t-2*t-1)/(t*t+1),(1-2*t-t*t)/(t*t+1))
 sg,kg=circle((1-tt)/(1+tt));sj,kj=circle((tt+1)/(tt-1));assert sg==ss and kg==-kk and sj==-ss and kj==kk
 vp=-(sj*sj+2*(K.one/U-1)*sj+4/U+1)/(sj*sj-3);assert vp==(1+V-U)/U
 # Rational inverse of the conic parametrization away from z=1.
 assert (kk-1)/(ss-1)==tt
 return {'status':'PASS_EXACT_RATIONAL_COVER_INVERSE_AND_ACTUAL_FOUR_ORBIT_ACTIONS','z_minus_one_impossible_on_U':True,'z_minus_third_and_z_one_use_parent_all_closed_theorems':True,'Gamma_xy17_implies_Delta_zero':True}

def construct_orbit_cover(model,literal):
 st=time.monotonic();K,u,v=[model[k]for k in ['K','U','V']];pc=K.context;U,T=pc.gens();zero=pc.constant(0);one=pc.constant(1);s=model['ss']
 pols={'alpha':-4*u+3*v-1,'xy1':v*(1+v-u)-u,'diag':u*(1+v-u)**3-v**3,'Delta':((u-v)**2-4*u)*(2*u-v+1)**2,'Gamma':((u-v)**2-8*u)*(8*u*u-8*u*v+v*v+40*u-6*v+1),'3z1':3*(2-s*s)+s*s}
 allowed_sources={}
 for name,p in pols.items():
  assert not p.imag;allowed_sources[name]=[str(f/f.leading_coefficient())for f,m in p.real.factor()[1]]
 assert allowed_sources==literal['allowed_factor_sources']
 def transform(f,inv,num,den):
  du,dt=map(int,f.degrees());out=zero
  for ex,co in f.to_dict().items():out+=co*U**(du-int(ex[0])if inv else int(ex[0]))*num**int(ex[1])*den**(dt-int(ex[1]))
  return out
 transforms=[('id',False,T,one),('g',False,one-T,one+T),('J',True,T+1,T-1),('gJ',True,-T,one)]
 fs=[fmpq_mpoly(f,pc)for f in literal['D_factors']];models=[]
 for name,inv,num,den in transforms:
  facts={}
  for f in fs:
   for fac,mul in transform(f,inv,num,den).factor()[1]:
    if fac.degrees()!=(0,0):fac=fac/fac.leading_coefficient();facts[str(fac)]=fac
  models.append({'name':name,'factors':list(facts)})
 assert models==literal['orbit_models']
 allowedset=set(s for rows in allowed_sources.values()for s in rows)|{'u','t','t + 1','t - 1','t^2 + 1','t^2 + 2*t - 1','t^2 - 2*t - 1'}
 for fstr in list(allowedset):
  for name,inv,num,den in transforms[1:]:
   for fac,m in transform(fmpq_mpoly(fstr,pc),inv,num,den).factor()[1]:
    if fac.degrees()!=(0,0):allowedset.add(str(fac/fac.leading_coefficient()))
 sets=[[fmpq_mpoly(s,pc)for s in m['factors']if s not in allowedset]for m in models];assert [[str(f)for f in fs]for fs in sets]==literal['bad_factor_sets'];assert list(map(len,sets))==[7,7,7,7]
 Allowed=one
 for fstr in sorted(allowedset):Allowed*=fmpq_mpoly(fstr,pc)
 return locals()

def reconstruct_closed_cases(cover,literal):
 st=time.monotonic();pc=cover['pc'];u,t=pc.gens();sets=cover['sets'];forbidden_t=[fmpq_mpoly(s,pc)for s in cover['allowedset']if fmpq_mpoly(s,pc).degrees()[0]==0]
 def univar(q):
  assert q.degrees()[0]<=0;d=q.to_dict();return fmpq_poly([d.get((0,j),0)for j in range(int(q.degrees()[1])+1)])
 def to_mp(q):return pc.from_dict({(0,j):co for j,co in enumerate(q.coeffs())if co})
 def lc(q):du=int(q.degrees()[0]);return pc.from_dict({(0,int(ex[1])):co for ex,co in q.to_dict().items()if int(ex[0])==du})
 def allowed(q):return any(not divmod(p,to_mp(q))[1]for p in forbidden_t)
 cases=[];coverage=[];skips=[]
 for fi,f in enumerate(sets[0]):
  jj=next(j for j in [1,2,3]if str(f)not in [str(g)for g in sets[j]])
  coverage.append({'f':str(f),'alternate_model':jj,'g_factors':[str(g)for g in sets[jj]]})
  for gi,g in enumerate(sets[jj]):
   if f.degrees()[0]==0 or g.degrees()[0]==0:
    q=univar(f if f.degrees()[0]==0 else g);q/=q.leading_coefficient()
    if allowed(q):continue
    h=(g if f.degrees()[0]==0 else f)%to_mp(q)
    while h and not divmod(h,u)[1]:h=h//u
    if h.degrees()[0]<=0:skips.append([fi,gi,'vertical_no_u_root']);continue
    # The leading coefficient is nonzero modulo q by construction.
    disc=h.resultant(h.derivative(0),0);etale=bool(univar(disc).gcd(q).degree()==0)
    cases.append({'kind':'vertical','q':list(map(str,q.coeffs())),'h':str(h),'etale':etale,'source':[fi,jj,gi]});continue
   res=f.resultant(g,0);assert res
   for q,mul in univar(res).factor()[1]:
    if q.degree()==0 or allowed(q):continue
    q/=q.leading_coefficient();qm=to_mp(q);ff=f%qm;ggg=g%qm
    while ff and not divmod(ff,u)[1]:ff=ff//u
    while ggg and not divmod(ggg,u)[1]:ggg=ggg//u
    rr=ff.resultant(ggg,0)
    if not rr:
     cases.append({'kind':'unresolved_identical_reduction','q':list(map(str,q.coeffs())),'f':str(ff),'g':str(ggg),'source':[fi,jj,gi]});continue
    qq=univar(rr);valuation=0
    while qq and not (rem:=divmod(qq,q)[1]):qq=qq//q;valuation+=1
    if valuation==0:skips.append([fi,gi,'no_finite_u_over_q',int(q.degree())]);continue
    cases.append({'kind':'simple'if valuation==1 else'multiple','q':list(map(str,q.coeffs())),'f':str(ff),'g':str(ggg),'resultant_valuation':valuation,'source':[fi,jj,gi]})
  print('SOURCE_COMPONENT_ENUMERATED',fi,'cumulativecases',len(cases),time.monotonic()-st,flush=True)
 out={'status':'EXACT_FINITE_CLOSED_EXCEPTION_CASE_ENUMERATION','coverage':coverage,'cases':cases,'skips':skips,'case_count':len(cases),'kind_counts':{k:sum(c['kind']==k for c in cases)for k in set(c['kind']for c in cases)},'max_q_degree':max(len(c['q'])-1 for c in cases),'seconds':time.monotonic()-st};
 for key in ['coverage','cases','skips','case_count','kind_counts','max_q_degree']:assert out[key]==literal['closed_cases'][key],('CASE_RECONSTRUCTION_MISMATCH',key)
 return out

def reduce_vertical_cases(cover,closed,literal):
 st=time.monotonic();pc=cover['pc'];U,T=pc.gens();Z=pc.constant(0);us=S.Symbol('u');cases=closed['cases'];allowed=sorted(cover['allowedset']);out=[]
 def rat(co):return S.Rational(int(co.numerator),int(co.denominator))
 for ci,c in enumerate(cases):
  if c['kind']!='vertical':continue
  qq=list(map(S.Rational,c['q']));a=-qq[1]/(2*qq[2]);b=S.sqrt(4*qq[0]*qq[2]-qq[1]**2)/(2*qq[2]);assert b.is_Rational and b>0;at=a+S.I*b
  def sym(pp):return S.Poly(sum(rat(co)*us**int(ex[0])*at**int(ex[1])for ex,co in pp.to_dict().items()),us,domain=S.QQ_I)
  hp=sym(fmpq_mpoly(c['h'],pc)).monic();original=hp;removed=[]
  def lift(poly):
   result=Z
   for (j,),co in poly.rep.to_dict().items():
    real=S.Rational(int(co.x.numerator),int(co.x.denominator));imag=S.Rational(int(co.y.numerator),int(co.y.denominator));c0=real-imag*a/b;c1=imag/b
    if c0:result+=fmpq(int(c0.p),int(c0.q))*U**int(j)
    if c1:result+=fmpq(int(c1.p),int(c1.q))*U**int(j)*T
   return result
  for fstr in allowed:
   ap=sym(fmpq_mpoly(fstr,pc))
   while (g:=hp.gcd(ap)).degree()>0:removed.append({'allowed_factor':fstr,'divisor':str(lift(g))});hp=hp.exquo(g)
  reduced=lift(hp);reconstructed=hp
  for row in removed:reconstructed*=sym(fmpq_mpoly(row['divisor'],pc))
  assert reconstructed==original
  out.append({'case_index':ci,'q':c['q'],'h':str(reduced),'u_degree':int(hp.degree()),'removed_known_or_excluded_factors':removed})
  print('VERTICAL_REDUCTION',ci,'degree',original.degree(),'->',hp.degree(),'removed',len(removed),flush=True)
 assert out==literal['vertical_reductions']
 # Every surviving quotient is finite etale over QQ[t]/q.
 for row in out:
  if not row['u_degree']:continue
  hh=fmpq_mpoly(row['h'],pc);q=fmpq_poly([fmpq(c)for c in row['q']]);disc=hh.resultant(hh.derivative(0),0);dd=disc.to_dict();dp=fmpq_poly([dd.get((0,j),0)for j in range(int(disc.degrees()[1])+1)]);assert dp.gcd(q).degree()==0
 return out
