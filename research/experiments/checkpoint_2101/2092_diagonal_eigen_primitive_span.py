import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from importlib.machinery import SourceFileLoader
import sympy as s
from sympy.polys.rings import ring
from exact_polynomial_span_blocks import modular_members_by_blocks,certify_polynomial_span_blocks
ns={};exec(Path('work/2078_diagonal_eigen_localized_module.py').read_text().split('ss=[group(pp)',1)[0],ns);Popov=SourceFileLoader('primitive_span','work/2085_weak_popov_module.py').load_module();Lmod=ns['Lmod'];u=ns['u'];R,*_=ring(list(s.symbols('v:12'))+[u],s.QQ);q=R.gens[12]
def convert(row):
 dd={}
 for wm,pp in row.items():
  for e,co in enumerate(pp):
   if co:dd[tuple(int(x) for x in wm)+(int(e),)]=s.QQ.convert(co)
 return R.from_dict(dd)
def normalize(pp):
 old={m:co.n for m,co in ns['group'](pp).items()};new=Popov.primitive(old);col=next(iter(new));ratio,rem=divmod(old[col],new[col]);assert not rem and Lmod.unit_info(tuple(ratio));assert all(old[j]==ratio*new[j] for j in old);return convert(new),str(ratio)
ss=[normalize(pp) for pp in ns['raw']];tt=[normalize(pp) for pp in ns['tt']];degree=int(sys.argv[1]);sources=[pp*q**e for e in range(degree+1) for pp,ratio in ss];targets=[];labels=[]
for j,(target,ratio) in enumerate(tt):
 for aa,bb,cc in [(a,b,c) for a in range(3) for b in range(3) for c in range(3) if a+b+c<=2]:targets.append(target*q**aa*(q+1)**bb*(q+2)**cc);labels.append([j,aa,bb,cc])
print('PRIMITIVE_EIGEN_SPAN_INPUT',degree,len(sources),len(targets),flush=True);members,blocks=modular_members_by_blocks(sources,targets);report={'scope':'GlobalD0eigenbasisnormalizedbyverifiedknownunits;GFdiscoveryunlessQQidentityrecovered','degree':degree,'members':[labels[j] for j in members],'blocks':blocks,'source_knownunit_ratios':[ratio for pp,ratio in ss],'target_knownunit_ratios':[ratio for pp,ratio in tt]};print('PRIMITIVE_EIGEN_GF_MEMBERS',report['members'],flush=True)
chosen=[]
for target in range(5):
 choices=[j for j in members if labels[j][0]==target]
 if choices:chosen.append(min(choices,key=lambda j:(sum(labels[j][1:]),labels[j])))
if chosen:
 try:report['QQ_certificate']=certify_polynomial_span_blocks(sources,[targets[j] for j in chosen],max_primes=16);report['QQ_labels']=[labels[j] for j in chosen]
 except Exception as error:report['QQ_unresolved']=type(error).__name__+':'+str(error)[-500:]
Path(f'work/2092_diagonal_eigen_primitive_span_D{degree}.json').write_text(json.dumps(report,indent=2)+'\n')
