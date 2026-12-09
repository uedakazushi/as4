import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from flint import fmpq_poly
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_known_unit_polynomial_rows import primitive_with_unit_ratio
from exact_polynomial_span_blocks import modular_members_by_blocks,certify_polynomial_span_blocks
from scalar_quarter_fixed_projection_kernel import PAIRS
r=json.load(open('work/1943_traceful_compact_chi0.json'));t=s.Symbol('t',real=True);u=s.Symbol('u',real=True);N=s.Matrix([[s.sympify(co,locals={'t':t}) for co in row] for row in r['kernel']]);N=(N*t*(t+1)).applyfunc(s.cancel).subs(t,u+1)
for j in [4,6]:N[:,j]=s.zeros(66,1)
D=native_pfaffians(N,(u,),());g=D['context'].gens();R,*_=ring(list(s.symbols('v:12'))+[u],s.QQ);q=R.gens[-1]
def normalize(pp):
 dd={}
 for mon,co in pp.to_dict().items():dd.setdefault(tuple(int(e) for e in mon[:12]),{})[int(mon[12])]=co
 original={wm:fmpq_poly([cc.get(i,0) for i in range(max(cc)+1)]) for wm,cc in dd.items()};row,ratio=primitive_with_unit_ratio(original);result={}
 for wm,pp in row.items():
  for e,co in enumerate(pp):
   if co:result[wm+(int(e),)]=s.QQ.convert(co)
 return R.from_dict(result)
sw=[2,1,2,1,1,0,2,1,1,1,1,0];ee=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1];free=r['free_rows'];vw=[sw[PAIRS[j][0]]+sw[PAIRS[j][1]] for j in free];ve=[ee[PAIRS[j][0]]*ee[PAIRS[j][1]] for j in free];pe=s.prod(ee[:6]);pdeg=sum(sw[:6]);cross=list(itertools.product([0,1,9,11],[3,7,10]));desired={(pdeg+vw[j]+vw[k],pe*ve[j]*ve[k]) for j,k in cross};raw=[]
for ix,pp in D['sources']:
 if not pp:continue
 degree=sum(sw[j] for j in ix);char=s.prod(ee[j] for j in ix)
 for j in range(12):
  if j not in [4,6] and (degree+vw[j],char*ve[j]) in desired:raw.append(normalize(pp*g[j]))
degree=int(sys.argv[1]);sources=[pp*q**e for e in range(degree+1) for pp in raw];targets=[];labels=[]
for j,k in cross:
 base=normalize(D['SS']*g[j]*g[k])
 for aa,bb,cc in [(a,b,c) for a in range(2) for b in range(2) for c in range(2) if a+b+c<=2]:targets.append(base*q**aa*(q+1)**bb*(q+2)**cc);labels.append([j,k,aa,bb,cc])
print('CROSS_INPUT',degree,len(sources),len(targets),vw,ve,flush=True);members,blocks=modular_members_by_blocks(sources,targets);report={'degree':degree,'members':[labels[j] for j in members],'blocks':blocks};print('CROSS_GF_MEMBERS',report['members'],flush=True);chosen=[]
for j,k in cross:
 options=[ix for ix in members if labels[ix][:2]==[j,k]]
 if options:chosen.append(min(options,key=lambda ix:(sum(labels[ix][2:]),labels[ix])))
if chosen:
 try:report['QQ_certificate']=certify_polynomial_span_blocks(sources,[targets[j] for j in chosen],max_primes=20);report['QQ_labels']=[labels[j] for j in chosen];print('CROSS_QQ_PASS',report['QQ_labels'],flush=True)
 except Exception as error:report['QQ_unresolved']=type(error).__name__+':'+str(error)[-500:];print(report['QQ_unresolved'],flush=True)
Path(f'work/2103_diagonal_cross_span_D{degree}.json').write_text(json.dumps(report,indent=2)+'\n')
