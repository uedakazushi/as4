import sys,json,math
from pathlib import Path
sys.path.insert(0,'code')
prefix=Path('work/1841_three_full_primitive_input.py').read_text();prefix=prefix[:prefix.index("Path('work/1841_three_full_primitive_metadata.json')")];exec(prefix)
from itertools import combinations
from flint import fmpq_mpoly_ctx
from scalar_quarter_nonreduced_211_cas import replay
sub=[ctx.constant(1) if j==0 else g for j,g in enumerate(gens)];pivot=(0,1,6,7);pa=np['pfaffian'](pivot).compose(*sub);assert pa==-gens[10]**4/2
remaining=[j for j in range(12) if j not in pivot];polys=[];indices=[]
for ix in combinations(remaining,4):
 p=np['pfaffian'](tuple(sorted(pivot+ix))).compose(*sub)
 if p:polys.append(primitive(p)[0]);indices.append(list(ix))
P=np['SS'].compose(*sub);cc=fmpq_mpoly_ctx.get(tuple(['v'+str(j) for j in range(1,9)]+['x','y','z','u','h','t']),ordering='lex');vs=cc.gens()
def conv(p):return cc.from_dict({mon[1:]+(0,0,0):co for mon,co in p.to_dict().items()})
def integer(p):
 scale=1
 for co in p.to_dict().values():scale=math.lcm(scale,int(co.denominator))
 pp=p*scale;content=0
 for co in pp.to_dict().values():content=math.gcd(content,int(co.numerator))
 return pp/content if content else pp
q=[integer(conv(p)) for p in polys]+[vs[-3]*vs[-6]*vs[-5]*vs[-4]-1,vs[-2]*conv(P)-1,vs[-1]*vs[0]-1]
script='ring r=0,('+','.join(cc.names())+'),dp;\nideal I='+','.join(map(str,q))+';\nideal G=slimgb(I);if(reduce(poly(1),G)!=0){ERROR("Unit control");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Original equation");}}print("TOP_K_PIVOT70_UNIT_PASS");quit;\n';Path('work/1861_top_K_pivot70.sing').write_text(script);print('TOP_K_PIVOT70_START','Pf4',pa,'count',len(polys),'bytes',len(script),flush=True)
r=replay(script,'pivot70','scalar_quarter_three_mixed_top_K_pivot70_discovery','TOP_K_PIVOT70_UNIT_PASS',timeout=240);Path('work/1861_top_K_pivot70_result.json').write_text(json.dumps(r,indent=2)+'\n');print('TOP_K_PIVOT70_UNIT_PASS',flush=True)
