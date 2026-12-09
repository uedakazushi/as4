import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span_blocks import modular_members_by_blocks,certify_polynomial_span_blocks
r=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));u=s.Symbol('u',real=True);N=s.Matrix([[s.sympify(co,locals={'u':u}) for co in row] for row in r['kernel']]);data=native_pfaffians(N,(u,),(u,));ctx=data['context'];g=ctx.gens();weights=[3,3,3,2,2,3,3,2,2,2,1,1];raw=[]
for ix,pp in data['sources']:
 if not pp:continue
 ww={sum(mon[j]*weights[j] for j in range(12)) for mon in pp.to_dict()};assert len(ww)==1
 for j in range(12):
  if next(iter(ww))+weights[j] in [11,13]:raw.append(pp*g[j])
degree=int(sys.argv[1]);sources_native=[pp*g[12]**e for e in range(degree+1) for pp in raw];indices=[3,4,7,8,9];base_targets=[data['SS']*g[j]**2 for j in indices]+[data['SS']*(g[2]-(g[12]+1)*g[5])**2];targets_native=[];labels=[]
for j,pp in enumerate(base_targets):
 for aa,bb,cc in [(aa,bb,cc) for aa in range(3) for bb in range(3) for cc in range(3) if aa+bb+cc<=2]:
  targets_native.append(pp*g[12]**aa*(g[12]+1)**bb*(g[12]+2)**cc);labels.append([j,aa,bb,cc])
R,*_=ring(list(s.symbols('v:12'))+[u],s.QQ)
def convert(pp):return R.from_dict({mon:s.QQ.convert(co) for mon,co in pp.to_dict().items()})
sources=list(map(convert,sources_native));targets=list(map(convert,targets_native));print('D0_GLOBAL_SPAN_SOURCE',degree,len(raw),len(sources),len(targets),'den',data['unit_denominator_exponents'],flush=True);members,blocks=modular_members_by_blocks(sources,targets);report={'scope':'GF1009discoveryonlyunlessexactQQidentityverified','source_parameter_degree':degree,'members':[labels[j] for j in members],'blocks':blocks};print('D0_GLOBAL_GF_MEMBERS',report['members'],flush=True)
Path(f'work/2033_diagonal_zero_global_span_D{degree}.json').write_text(json.dumps(report,indent=2)+'\n')
