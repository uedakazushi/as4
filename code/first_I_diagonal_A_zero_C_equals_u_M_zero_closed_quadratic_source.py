"""M=0 actual source, derived q=k^2-2k-1 support, all two conjugates.

Only t=k^2+1 newly inverted, after t(n+3r)=2(r-1) proves it a unit.
"""
import json,resource,signal,time
from flint import fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3
 t=k*k+1;M=t*(n+3*r)-2*(r-1);q=k*k-2*k-1;K=r*k-k*k-k-1;J=r-2*k-1;H=r-3*k-2;L=n*r+r*r-r+1;Z=2*k*k*r*r+(k*k+3)*r-t;assert r*M-t*L==Z
 nv=-3*r*t+2*(r-1);LV=nv*r+t*(r*r-r+1);assert LV==-Z;work=[r,r-1,r+1,K,J,H,LV,nv,nv-t,nv+t,nv-3*t];a.units=[k,k-1,k+1,t]+work
 x=json.load(open(ROOT/'work/A_zero_C_equals_u_quadratic_algebra_module_source.json'));rows=[[a.decode(v)for v in row]for row in x['actual_module_generators'][::2]];assert len(rows)==16 and rows[1][1]==a.poly(-r*M/2)
 def image(P):
  out=a.Z
  for i in range(max(0,int(P.degrees()[0])),-1,-1):
   p=a.C.from_dict({(0,)+m[1:]:c for m,c in P.to_dict().items()if m[0]==i});out=a.add(a.mul(out,a.norm(nv,t)),a.poly(p))
  return out
 def fract(v):return a.mul(image(v[0]),a.inv(image(v[1])))
 mapped=[[fract(v)for v in row]for row in rows];disc=fract(a.decode(x['actual_essential_discriminant']));target=[fract(a.decode(v))for v in x['actual_P_target']]
 assert mapped[1][1]==a.Z and mapped[1][0]==a.norm(k*q*(r+1)*Z*K*K,t)
 assert mapped[1][0]==a.mul(a.poly(-k*q*(r+1)*K*K),a.norm(LV,t))
 for row in mapped+[target,[disc]]:
  for p,d in row:a.unit(d)
 def normal(row,units):
  den=a.o
  for p,d in row:den=a.pmul(den,d//den.gcd(d))
  a.unit(den);pp=[a.pmul(p,den//d)for p,d in row];G=a.z
  for p in pp:G=G.gcd(p)
  unit=a.o
  if G:
   for f in units:
    while not G.is_constant()and not G%f:G=G//f;unit=a.pmul(unit,f)
  scale=a.norm(den,unit);a.unit(scale[0]);a.unit(scale[1]);ans=[p//unit for p in pp]
  for p,v in zip(ans,row):assert a.mul(v,scale)==a.poly(p)
  return ans,scale
 ctx=fmpq_mpoly_ctx.get(('r','z','k'))
 def close(pp,phase):
  vals=[]
  for p in pp:
   quot,rem=divmod(p,q);assert a.bound(a.pmul(quot,q)+rem)==p;assert rem.degrees()[2]<=1;vals.append(a.bound(rem))
  return ctx.from_dict({(m[1],phase*e,m[2]):c for e in range(len(vals))for m,c in vals[e].to_dict().items()})
 texts=[];scales=[]
 for row in mapped:
  pp,scale=normal(row,a.units);texts.append(str(close(pp,1)));scales.append(a.encode(scale))
 pp,scale=normal([a.poly(-disc[0]),a.poly(disc[1])],a.units);texts.append(str(close(pp,2)));scales.append(a.encode(scale))
 pp,ps=normal(target,[r,r-1,r+1,k,k-1,k+1,K,J,H,t]);PT=close(pp,1)
 out={'status':'ACTUAL_M_ZERO_AS_SUPPORT_q_ZERO_AND_ALL_TWO_CONJUGATE_NECESSARY_SOURCE','parameters':['r','z','k'],'coefficient_minpoly':'k^2-2*k-1','derived_unit_t':'k^2+1;onM0,t*(n+3r)=2*(r-1)','actual_M_text':str(M),'actual_Z_text':str(Z),'actual_n_on_M_zero':a.encode(a.norm(nv,t)),'actual_small_linear_leading_coefficient':a.encode(rows[1][1]),'actual_small_linear_on_M_zero':list(map(a.encode,mapped[1])),'actual_rM_minus_tL_equals_Z':True,'actual_q_zero_forced_by_workingunit_L':True,'actual_mapped_linear_source':[[a.encode(v)for v in row]for row in mapped],'actual_mapped_discriminant':a.encode(disc),'actual_closed_source_texts':texts,'actual_closed_source_unit_scales':scales,'actual_closed_P_target_text':str(PT),'actual_closed_P_target_unit_scale':a.encode(ps),'actual_M_zero_working_unit_numerators':list(map(str,a.units)),'all_Horner_normalization_and_q_division_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_M_zero_closed_quadratic_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_M_ZERO_ALL_CLOSED_QUADRATIC_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
