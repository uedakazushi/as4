import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span_blocks import modular_members_by_blocks,certify_polynomial_span_blocks
a,b,c,d=Y;D=reconstruct([a*a,b*b,a*c-a*d,a*c-b*c,-b*d,c*d+a*b]);t=s.Symbol('t',real=True);native=native_pfaffians(D['kernel'],(t,),());ctx=native['context'];gens=ctx.gens();raw=[p for ix,p in native['sources'] if p];R,*_=ring(list(s.symbols('v:12'))+[t],s.QQ)
def convert(p):return R.from_dict({m:s.QQ.convert(co) for m,co in p.to_dict().items()})
sources=[convert(g*p) for g in gens[:12] for p in raw];targets=[convert(native['SS']*g*g) for g in gens[:12]];print('J1_D2_NATIVE_CONVERSION',len(sources),flush=True);members,blocks=modular_members_by_blocks(sources,targets);print('J1_D2_GF_MEMBERS',members,flush=True);report={'scope':'GF1009discoveryunlessQQidentitiesreplayed','members':members,'blocks':blocks}
if members:
 try:report['QQ_certificate']=certify_polynomial_span_blocks(sources,[targets[j] for j in members],max_primes=16)
 except Exception as e:report['QQ_unresolved']=str(e)
Path('work/2017_jordan_one_D2_span.json').write_text(json.dumps(report,indent=2)+'\n')
