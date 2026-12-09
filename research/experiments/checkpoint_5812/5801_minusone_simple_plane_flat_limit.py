from pathlib import Path
import json,sys,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from first_I_double_cubic_simple_marked_growth import build_simple_marked_chart
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
st=time.monotonic();m=build_simple_marked_chart('.');F=m['F'];fc=F.context;r,u,f,t=fc.gens();sub=[r,-(4*t*f+1)/6+(r+1)*u,f,t];lc=fmpq_mpoly_ctx.get(('u','f','t'));U,FF,TT=lc.gens();zero=lc.constant(0);one=lc.constant(1);original=[];limit=[]
for j,v in enumerate(m['V']):
 nv=GaussianMultivariateFraction(F,v.real.compose(*sub),v.imag.compose(*sub),v.den.compose(*sub),True);original.append({'n':str(nv.real),'d':str(nv.den)})
 def ev(p):
  out=zero
  for ex,c in p.to_dict().items():out+=c*(-1)**int(ex[0])*U**int(ex[1])*FF**int(ex[2])*TT**int(ex[3])
  return out
 n,d=ev(nv.real),ev(nv.den);assert d and d.total_degree()==0;limit.append(n/fmpq(d.to_dict()[(0,0,0)]))
# Convert original V to weighted Z with u=T*U, f=F, w=T*W; all coefficients descend to tau=T².
weights=[0,1,0,1,1,0,1,0,1,0,0,1];plane=[];Tp=fmpq_poly([0,1])
for j,v in enumerate(limit):
 groups={}
 for ex,c in v.to_dict().items():groups.setdefault(ex[:2],{})[ex[2]]=c
 row=[]
 for key in[(1,0),(0,1),(0,0)]:
  dd=groups.get(key,{});p=fmpq_poly([dd.get(i,0)for i in range(max(dd,default=0)+1)])
  if key!=(0,1):p*=Tp
  if weights[j]:assert not p(0);p//=Tp
  assert all(not p[i]for i in range(1,len(p),2));row.append(fmpq_poly([p[i]for i in range(0,len(p),2)]))
 plane.append(row)
assert plane[5]==[fmpq_poly([]),fmpq_poly([1]),fmpq_poly([])]and plane[11]==[fmpq_poly([]),fmpq_poly([]),fmpq_poly([1])];assert plane[6][0].degree()==0 and plane[6][0]
out={'status':'PASS_REGULAR_SIMPLE_MARKER_PLANE_FLAT_LIMIT_AT_R_MINUSONE_ALL_TAU','regularization':'s=-(4*t*f+1)/6+(r+1)*u; u=T*U,f=F,w=T*W','all12_original_auxiliary_coordinates_regular_at_r_minus1':True,'regularized_V_before_specialization':original,'original_V_at_r_minus1':list(map(str,limit)),'weighted_plane_coefficients':[[list(map(str,p.coeffs()))for p in row]for row in plane],'constant_rank3_all_tau_by_Z5_Z11_and_Ucoefficient_of_Z6':True,'seconds':time.monotonic()-st};Path('work/5801_minusone_simple_plane_flat_limit.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'planeZ6',[str(p)for p in plane[6]],'seconds',out['seconds'],flush=True)
