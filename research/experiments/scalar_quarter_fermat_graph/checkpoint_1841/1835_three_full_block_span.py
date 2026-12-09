import sys,json,time
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations_with_replacement
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span_blocks import support_blocks,modular_members_by_blocks,certify_polynomial_span_blocks
rec=json.load(open('work/1800_three_mixed_compact_unit_data.json'));params=s.symbols('x y z',real=True);loc=dict(zip(rec['parameters'],params));K=s.Matrix([[s.sympify(c,locals=loc) for c in row] for row in rec['kernel']]);np=native_pfaffians(K,params,[params[1]]);ctx=np['context'];gens=ctx.gens();raw=[(ix,p) for ix,p in np['sources'] if p];degree=int(sys.argv[1]);P=np['SS'];sources=[];labels=[]
for dd in range(degree+1):
 for mult in combinations_with_replacement(range(3),dd):
  factor=ctx.constant(1)
  for j in mult:factor*=gens[9+j]
  for ix,p in raw:sources.append(p*factor);labels.append({'Pf8_indices':list(ix),'parameter_multiplier':list(mult)})
targets=[gens[10]*P*gens[j] for j in range(9)];R,*_=ring(list(s.symbols('v:9'))+list(params),s.QQ)
def poly(p):return R.from_dict({m:s.QQ.convert(co) for m,co in p.to_dict().items()})
sources=[poly(p) for p in sources];targets=[poly(p) for p in targets];print('FULL_THREE_BLOCK_DISCOVERY','sources',len(sources),'den',np['unit_denominator_exponents'],'block_shapes',[(len(ii),len(jj)) for ii,jj,tt in support_blocks(sources,targets)],flush=True)
members,blocks=modular_members_by_blocks(sources,targets);print('FULL_THREE_BLOCK_MEMBERS',members,flush=True);report={'degree':degree,'modular_members':members,'GF_support_blocks':blocks,'source_labels':labels,'status':'discovery_only'}
if members:
 cert=certify_polynomial_span_blocks(sources,[targets[j] for j in members],max_primes=24);report['exact_certificate']=cert;report['status']='full_QQ_identities_PASS';print('FULL_THREE_EXACT_IDENTITIES_PASS',members,flush=True)
Path('work/1835_three_full_D'+str(degree)+'_span.json').write_text(json.dumps(report,indent=2,default=int)+'\n')
