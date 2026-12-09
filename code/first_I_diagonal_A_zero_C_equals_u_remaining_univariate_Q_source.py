"""Remaining C=u KJHL-unit AS source: one affine projective ratio x.
Use verified unit-pair row, normalize b=u,F=u*f,G=g, descend evenu to r.
Pull only the S-free positive Q rows, giving degree<=2 polynomials in x.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));N,R,K=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;J=R-2*K-1;H=R-3*K-2;KK=R*K-K*K-K-1;L=N*R+R*R-R+1;a.units=[N,N-1,N+1,N-3,R,R-1,R+1,K,K-1,K+1,J,H,KK,L];z,o=a.Z,a.O;old=json.load(open(ROOT/'work/A_zero_C_equals_u_KJHL_unit_beta_pair_kernel.json'));source=json.load(open(ROOT/'work/A_zero_C_equals_u_KJHL_unit_five_frame_affine_r_source.json'))
 def oldmap(v,u_shift=0):
  assert not v['imag']
  def poly(data,shift):
   dd={}
   for m,c in data:
    assert m[2]==0 and m[1]+shift>=0 and (m[1]+shift)%2==0;dd[(m[0],(m[1]+shift)//2,m[3])]=fmpq(c)
   return a.bound(a.C.from_dict(dd))
  return a.norm(poly(v['real'],u_shift),poly(v['den'],0))
 U=(R-1)*(K+1);NN=N+R;A=R*J*NN-U;B=A+(K+1)*R*NN*NN;d=oldmap(old['actual_F_G_beta_linear_row'][2]);assert oldmap(old['actual_F_G_beta_linear_row'][0])==a.poly(A);assert oldmap(old['actual_F_G_beta_linear_row'][1],-1)==a.poly(B);vf=a.add(a.norm(-R*J*J,U*U*(K+1)),a.norm(-(R*J*NN+U),U*U));vg=a.norm(R*J*J,U*U*(K+1));assert oldmap(old['actual_F_G_pair_Bezout'][0])==vf and oldmap(old['actual_F_G_pair_Bezout'][1],1)==vg;assert a.add(a.mul(a.poly(A),vf),a.mul(a.poly(B),vg))==o;ff=[a.neg(a.mul(vf,d)),a.poly(B)];gg=[a.neg(a.mul(vg,d)),a.poly(-A)]
 def conv(P,Q):
  out=[z for _ in range(len(P)+len(Q)-1)]
  for i,p in enumerate(P):
   for j,q in enumerate(Q):out[i+j]=a.add(out[i+j],a.mul(p,q))
  return out
 fp=[[o],ff,conv(ff,ff)];gp=[[o],gg,conv(gg,gg)];ctx=fmpq_mpoly_ctx.get(('n','r','s','f','g','k'));targetctx=fmpq_mpoly_ctx.get(('n','r','k','x'));records=[];texts=[];indices=[]
 for idx in source['S_free_source_indices']:
  p=fmpq_mpoly(source['source_texts'][idx],ctx);groups={}
  for m,c in p.to_dict().items():assert m[2]==0 and m[3]+m[4]<=2;groups.setdefault((m[3],m[4]),{})[(m[0],m[1],m[5])]=c
  out=[z,z,z]
  for (f,g),dd in groups.items():
   values=conv(fp[f],gp[g]);coef=a.poly(a.C.from_dict(dd))
   for j,v in enumerate(values):out[j]=a.add(out[j],a.mul(coef,v))
  original_index=source['source_original_frame_indices'][idx]
  if original_index==10:assert out==[z,z,z],'ACTUAL_BETA_LINEAR_ROW_PULLS_IDENTICALLY_ZERO'
  D=a.o
  for p,dn in out:a.unit(dn);D=a.pmul(D,dn//D.gcd(dn))
  a.unit(D);pp=[a.pmul(p,D//dn)for p,dn in out];content=a.z
  for p in pp:content=content.gcd(p)
  unit=a.o
  if content:
   for f in a.units:
    while not content.is_constant()and not content%f:content=content//f;unit=a.pmul(unit,f)
  pp=[p//unit for p in pp];scale=a.norm(D,unit);a.unit(scale[0]);a.unit(scale[1])
  for p,v in zip(pp,out):assert a.mul(v,scale)==a.poly(p)
  degree=max([0]+[j for j,p in enumerate(pp)if p]);poly=targetctx.from_dict({tuple(m)+(j,):c for j,p in enumerate(pp)for m,c in p.to_dict().items()});records.append({'source_index':idx,'source_original_frame_index':original_index,'raw_coefficients':list(map(a.encode,out)),'unit_scale':a.encode(scale),'degree':degree,'primitive_coefficients':[a.encode(a.poly(p))for p in pp]});texts.append(str(poly));indices.append(idx);print('CU_REMAINING_UNIVARIATE_ROW',original_index,'degree',degree,'terms',[len(p.to_dict())for p in pp],'products',a.products,'seconds',time.monotonic()-st,flush=True)
 for v in ff+gg+[vf,vg,d]:a.unit(v[1])
 out={'status':'ACTUAL_REMAINING_C_EQUALS_U_AS_NECESSARY_UNIVARIATE_QUADRICS_IN_ONE_PROJECTIVE_RATIO','parameters':['n','r','k','x'],'actual_f_from_x':list(map(a.encode,ff)),'actual_g_from_x':list(map(a.encode,gg)),'actual_unit_pair_parameter_Bezout':[a.encode(vf),a.encode(vg)],'actual_beta_normalization':'b=u,F=u*f,G=g;oldunitpairfreeparameter=x,r=u2;allurootskept','actual_original_S_free_source_indices':indices,'actual_univariate_source_records':records,'actual_univariate_source_texts':texts,'workingunits':list(map(str,a.units)),'actual_d_parameter_map':a.encode(d),'all_source_normalization_and_unit_pair_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_remaining_univariate_Q_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_REMAINING_UNIVARIATE_Q_SOURCE',len(texts),a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
