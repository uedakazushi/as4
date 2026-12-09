import sys,json,math,time
from pathlib import Path
sys.path.insert(0,'code')
exec(Path('work/1841_three_full_primitive_input.py').read_text())
from itertools import combinations
from flint import fmpq_mpoly_ctx
from scalar_quarter_nonreduced_211_cas import replay
borders=[np['pfaffian'](tuple(range(6))+(j,k)) for j,k in combinations(range(6,12),2)];P=np['SS'];supports=[{j for j,e in enumerate(mon[:9]) if e} for mon in P.to_dict()]
for n in range(1,10):
 candidates=[q for q in combinations(range(9),n) if all(set(q)&mon for mon in supports)]
 if candidates:chosen=list(candidates[0]);break
print('PRIMITIVE_SCHUR_COVER',chosen,'alternatives',len(candidates),flush=True)
def script_for(zero=(),one=None):
 sub=[ctx.constant(0) if j in zero else ctx.constant(1) if j==one else g for j,g in enumerate(gens)];remaining=[j for j in range(9) if j not in zero and j!=one];ss=P.compose(*sub);pp=[p.compose(*sub) for p in borders];pp=[primitive(p)[0] for p in pp if p]
 names=['v'+str(j) for j in remaining]+['x','y','z','u','h'];cc=fmpq_mpoly_ctx.get(tuple(names),ordering='lex')
 def conv(p):return cc.from_dict({tuple(mon[j] for j in remaining)+mon[9:]+(0,0):co for mon,co in p.to_dict().items()})
 def integer(p):
  scale=1
  for co in p.to_dict().values():scale=math.lcm(scale,int(co.denominator))
  q=p*scale;content=0
  for co in q.to_dict().values():content=math.gcd(content,int(co.numerator))
  return q/content if content else q
 vv=cc.gens();unit=vv[-2]*vv[-5]*vv[-4]*vv[-3]-1;inv=vv[-1]*conv(ss)-1;polys=[integer(conv(p)) for p in pp]+[integer(unit),integer(inv)]
 script='ring r=0,('+','.join(names)+'),dp;\nideal I='+','.join(map(str,polys))+';\nideal G=slimgb(I);if(reduce(poly(1),G)!=0){ERROR("Unit control");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Original equation");}}print("PRIMITIVE_SCHUR_GLOBAL_UNIT_PASS");quit;\n'
 return script
records=[]
for mode in ['global']+chosen:
 if mode=='global':zero=[];one=None;timeout=120
 else:one=mode;zero=chosen[:chosen.index(mode)];timeout=60
 script=script_for(zero,one);filename='work/1849_primitive_'+str(mode)+'.sing';Path(filename).write_text(script);print('PRIMITIVE_SCHUR_START',mode,'zeros',zero,'bytes',len(script),flush=True)
 try:
  rr=replay(script,'primitive_'+str(mode),'scalar_quarter_three_mixed_primitive_schur_discovery','PRIMITIVE_SCHUR_GLOBAL_UNIT_PASS',timeout=timeout);records.append({'mode':mode,'previous_zero':zero,'QQ_unit':rr});print('PRIMITIVE_SCHUR_UNIT_PASS',mode,flush=True)
  if mode=='global':break
 except Exception as e:records.append({'mode':mode,'previous_zero':zero,'unresolved':type(e).__name__+':'+str(e)[-200:]});print('PRIMITIVE_SCHUR_UNRESOLVED',mode,type(e).__name__,flush=True)
 Path('work/1849_primitive_cover.json').write_text(json.dumps({'cover':chosen,'records':records},indent=2)+'\n')
Path('work/1849_primitive_cover.json').write_text(json.dumps({'cover':chosen,'records':records},indent=2)+'\n')
