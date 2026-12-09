import sys,json
from pathlib import Path
from itertools import product
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.rings import ring
from exact_polynomial_span_blocks import modular_members_by_blocks,certify_polynomial_span_blocks
ns={};exec(Path('work/1955_traceful_chi1_global_module.py').read_text().split('source=[group')[0],ns)
ns['target_indices']=[1,4,10]
degree=int(sys.argv[1]);raw=ns['raw'];native=ns['native'];gens=ns['gens'];t=ns['t'];tgen=gens[12];R,*_=ring(list(s.symbols('v:12'))+[t],s.QQ)
def convert(p):return R.from_dict({m:s.QQ.convert(co) for m,co in p.to_dict().items()})
sources=[convert(pp*tgen**d) for d in range(degree+1) for pp in raw];targets=[];labels=[]
for j in ns['target_indices']:
 for aa,bb,cc in product(range(degree+1),repeat=3):
  if aa+bb+cc>degree:continue
  targets.append(convert(native['SS']*gens[j]*gens[j]*tgen**aa*(tgen-1)**bb*(tgen+1)**cc));labels.append([j,aa,bb,cc])
print('GLOBAL_ANSATZ_READY',degree,len(sources),len(targets),flush=True);members,blocks=modular_members_by_blocks(sources,targets);print('GLOBAL_ANSATZ_GF_MEMBERS',degree,[labels[j] for j in members],flush=True);rec={'parameter_source_degree':degree,'GF_members':[labels[j] for j in members],'blocks':blocks,'scope':'GFpolynomialmembershipdiscoveryONLYuntilQQcoefficientidentitiesverified'}
# Recover only one preferred known-unit multiplier per coordinate.
selected=[]
for var in ns['target_indices']:
 vv=[j for j in members if labels[j][0]==var]
 if vv:selected.append(min(vv,key=lambda j:sum(labels[j][1:])))
Path(f'work/1960_traceful_chi1_global_ansatz_D{degree}.json').write_text(json.dumps(rec,indent=2)+'\n')
if selected:
 try:rec['QQ_exact']=certify_polynomial_span_blocks(sources,[targets[j] for j in selected],max_primes=18);rec['QQ_target_labels']=[labels[j] for j in selected]
 except Exception as e:rec['QQ_unresolved']=str(e)[-500:]
Path(f'work/1960_traceful_chi1_global_ansatz_D{degree}.json').write_text(json.dumps(rec,indent=2)+'\n')
