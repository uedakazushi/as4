from pathlib import Path
head='''"""Exact finite orbit-patch cover of the rational Sunit parameter surface."""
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

'''
p=Path('work/5466_main_closed_exception_cases.py').read_text();a=p.index('def univar(');b=p.index("Path('work/5466_main_closed_exception_cases.json')");body=p[a:b]
# Keep the exact code and recorded ordering; eliminate file reads and global names.
body=body.replace('ctx.', 'pc.')
setup=" st=time.monotonic();pc=cover['pc'];u,t=pc.gens();sets=cover['sets'];forbidden_t=[fmpq_mpoly(s,pc)for s in cover['allowedset']if fmpq_mpoly(s,pc).degrees()[0]==0]\n"
module=head+'def reconstruct_closed_cases(cover,literal):\n'+setup+''.join(' '+ln+'\n'for ln in body.splitlines())+" for key in ['coverage','cases','skips','case_count','kind_counts','max_q_degree']:assert out[key]==literal['closed_cases'][key],('CASE_RECONSTRUCTION_MISMATCH',key)\n return out\n\n"
# Exact QQ(i) vertical quotient-algebra reduction.
p=Path('work/5468_main_vertical_case_reduction.py').read_text();a=p.index('def rat(co):');b=p.index("Path('work/5468_main_vertical_case_reduction.json')");body=p[a:b]
setup=" st=time.monotonic();pc=cover['pc'];U,T=pc.gens();Z=pc.constant(0);us=S.Symbol('u');cases=closed['cases'];allowed=sorted(cover['allowedset']);out=[]\n"
module+='def reduce_vertical_cases(cover,closed,literal):\n'+setup+''.join(' '+ln+'\n'for ln in body.splitlines())+" assert out==literal['vertical_reductions']\n # Every surviving quotient is finite etale over QQ[t]/q.\n for row in out:\n  if not row['u_degree']:continue\n  hh=fmpq_mpoly(row['h'],pc);q=fmpq_poly([fmpq(c)for c in row['q']]);disc=hh.resultant(hh.derivative(0),0);dd=disc.to_dict();dp=fmpq_poly([dd.get((0,j),0)for j in range(int(disc.degrees()[1])+1)]);assert dp.gcd(q).degree()==0\n return out\n"
Path('code/first_I_tzero_global_Sunit_finite_cover.py').write_text(module)
print('FINITE_COVER_MODULE_READY')
