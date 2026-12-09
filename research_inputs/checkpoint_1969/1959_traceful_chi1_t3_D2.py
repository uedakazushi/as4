import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span_blocks import modular_members_by_blocks,certify_polynomial_span_blocks
rec=json.load(open('work/1943_traceful_compact_chi1.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(co,locals={'t':t}).subs(t,3) for co in row] for row in rec['kernel']]);D=native_pfaffians(N,(t,),());ctx=D['context'];gens=ctx.gens();raw=[p for ix,p in D['sources'] if p];native_sources=[g*p for g in gens[:12] for p in raw];native_targets=[D['SS']*g*g for g in gens[:12]];R,*_=ring(list(s.symbols('v:12'))+[t],s.QQ)
def convert(p):return R.from_dict({m:s.QQ.convert(co) for m,co in p.to_dict().items()})
sources=list(map(convert,native_sources));targets=list(map(convert,native_targets));print('D2_NATIVE_CONVERSION',len(sources),flush=True);members,blocks=modular_members_by_blocks(sources,targets);print('D2_GF_MEMBERS',members,flush=True);report={'scope':'GF1009fiberdiscoveryunlessoriginalQQidentitiesverified','members':members,'blocks':blocks}
if False and members:
 try:report['QQ_certificate']=certify_polynomial_span_blocks(sources,[targets[j] for j in members],max_primes=16)
 except Exception as e:report['QQ_unresolved']=str(e)
Path('work/1959_traceful_chi1_t3_D2_span.json').write_text(json.dumps(report,indent=2)+'\n')
