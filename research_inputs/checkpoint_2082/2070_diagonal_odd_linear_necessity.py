import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span_blocks import modular_members_by_blocks,certify_polynomial_span_blocks
r=json.load(open('work/2028_diagonal_zero_J0_free_kernel.json'));u=s.Symbol('u',real=True);N=s.Matrix([[s.sympify(co,locals={'u':u}) for co in row] for row in r['kernel']])
for j in [3,4,7,8,9]:N[:,j]=s.zeros(66,1)
native=native_pfaffians(N,(u,),(u,));g=native['context'].gens();R,*_=ring(list(s.symbols('v:12'))+[u],s.QQ)
def convert(pp):return R.from_dict({mon:s.QQ.convert(co) for mon,co in pp.to_dict().items()})
raw=[pp for ix,pp in native['sources'] if pp];sources=[convert(pp*g[12]**degree) for degree in range(2) for pp in raw];target=native['SS']*(g[2]-(g[12]+1)*g[5]);targets=[];labels=[]
for aa,bb,cc in [(a,b,c) for a in range(3) for b in range(3) for c in range(3) if a+b+c<=2]:targets.append(convert(target*g[12]**aa*(g[12]+1)**bb*(g[12]+2)**cc));labels.append([aa,bb,cc])
print('ODD_LINEAR_NECESSITY_SOURCE',len(sources),len(targets),native['unit_denominator_exponents'],flush=True);members,blocks=modular_members_by_blocks(sources,targets);report={'scope':'ConditionalonF-oddpotential/fivecoordinateszero;onlyGFunlessQQidentityverified','members':[labels[j] for j in members],'blocks':blocks};print('ODD_LINEAR_GF_MEMBERS',report['members'],flush=True)
if members:
 try:report['QQ_certificate']=certify_polynomial_span_blocks(sources,[targets[members[0]]],max_primes=16);report['QQ_target_label']=labels[members[0]]
 except Exception as e:report['QQ_unresolved']=str(e)
Path('work/2070_diagonal_odd_linear_necessity.json').write_text(json.dumps(report,indent=2)+'\n')
