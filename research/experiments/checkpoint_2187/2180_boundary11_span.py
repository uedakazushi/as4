import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span_blocks import modular_members_by_blocks,certify_polynomial_span_blocks
a,b,c,d=Y;dummy=s.Symbol('dummy');D=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,c*d+a*b+a*c]);native=native_pfaffians(D['kernel'],(dummy,),());R,*_=ring(s.symbols('v:12'),s.QQ)
def convert(pp):
 dd={}
 for mon,co in pp.to_dict().items():assert mon[-1]==0;dd[tuple(int(e)for e in mon[:12])]=s.QQ.convert(co)
 return R.from_dict(dd)
raw={}
for ix,pp in native['sources']:
 if pp:
  qq=convert(pp);qq=qq/next(iter(qq.values()));raw[str(qq)]=qq
P=convert(native['SS']);vv=R.gens;report={}
for degree in [1,2]:
 sources=list(raw.values()) if degree==1 else [pp*v for v in vv for pp in raw.values()];targets=[P*v**degree for v in vv];print('BOUNDARY11_SPAN_START',degree,len(sources),flush=True);members,blocks=modular_members_by_blocks(sources,targets);report[str(degree)]={'GF_members':members,'blocks':blocks};print('BOUNDARY11_GF_MEMBERS',degree,members,flush=True)
 if members:
  try:report[str(degree)]['QQ_witness']=certify_polynomial_span_blocks(sources,[targets[j] for j in members],max_primes=16);print('BOUNDARY11_ORIGINAL_QQ_IDENTITIES_PASS',degree,members,flush=True)
  except Exception as error:report[str(degree)]['QQ_unresolved']=type(error).__name__+':'+str(error)[-400:];print(report[str(degree)]['QQ_unresolved'],flush=True)
 Path('work/2180_boundary11_span.json').write_text(json.dumps(report,indent=2)+'\n')
 if report[str(degree)].get('QQ_witness'):break
