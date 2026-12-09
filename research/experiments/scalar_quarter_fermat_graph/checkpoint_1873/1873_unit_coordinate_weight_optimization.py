import sys,json,time
sys.path.insert(0,'code')
from pathlib import Path
from flint import fmpq_mpoly_ctx
from exact_msolve_input import parse_expanded_integer_polynomial,write_native_msolve_input
src=Path('work/1860_top_K_open.sing').read_text();names=src.split('ring r=0,(')[1].split('),dp;')[0].split(',');allpolys=[parse_expanded_integer_polynomial(p,names) for p in src.split('ideal I=',1)[1].split(';',1)[0].split(',')];raw=[{m[:-3]:co for m,co in dd.items()} for dd in allpolys[:-3]];raw.append({m[:-3]:co for m,co in allpolys[-2].items() if m[-2]==1});weights=[[0]*3 for j in range(8)];start=time.monotonic()
# Individual source/SS equation may be multiplied by any known coordinate unit.
def transform(dd,ww):
 shifted=[]
 for m,co in dd.items():
  pp=tuple(m[8+k]+sum(ww[j][k]*m[j] for j in range(8)) for k in range(3));shifted.append((m[:8]+pp,co))
 mins=[min(m[8+k] for m,co in shifted) for k in range(3)]
 return {m[:8]+tuple(m[8+k]-mins[k] for k in range(3)):co for m,co in shifted},mins
def score(ww):
 deg=[];spans=[]
 for dd in raw:
  td,mins=transform(dd,ww);deg.append(max(sum(m) for m in td));spans.append(sum(max(m[8+k] for m in td) for k in range(3)))
 return max(deg),sum(deg),sum(spans),sum(abs(e) for row in ww for e in row)
current=score(weights);initial=current;print('UNIT_WEIGHTS_INITIAL',current,flush=True)
for iteration in range(12):
 best=None
 for j in range(8):
  for k in range(3):
   for step in [-1,1]:
    test=[list(row) for row in weights];test[j][k]+=step;value=score(test)
    if value<current and (best is None or value<best[0]):best=(value,test,j,k,step)
 if best is None:break
 current,weights,j,k,step=best;print('UNIT_WEIGHTS_IMPROVED',iteration,current,'coordinate',j,'param',k,'step',step,'seconds',round(time.monotonic()-start,2),flush=True)
 if time.monotonic()-start>45:break
out=[];contents=[]
for dd in raw:
 td,mins=transform(dd,weights)
 recovered={m[:8]+tuple(m[8+k]-sum(weights[j][k]*m[j] for j in range(8))+mins[k] for k in range(3)):co for m,co in td.items()};assert recovered==dd
 out.append(td);contents.append(mins)
ctx=fmpq_mpoly_ctx.get(tuple(names[:-3]),ordering='lex');polys=[ctx.from_dict(dd) for dd in out];P=polys.pop();gens=ctx.gens();saturation=gens[0]*gens[-3]*gens[-2]*gens[-1]*P;meta=write_native_msolve_input('work/1873_weighted_f4sat.in',names[:-3],polys+[saturation],469762049)
cc=fmpq_mpoly_ctx.get(tuple(names),ordering='lex');vv=cc.gens();convert=lambda pp:cc.from_dict({m+(0,0,0):co for m,co in pp.to_dict().items()});equations=[convert(p) for p in polys]+[vv[-3]*vv[-6]*vv[-5]*vv[-4]-1,vv[-2]*convert(P)-1,vv[-1]*vv[0]-1];script='ring r=0,('+','.join(names)+'),dp;\nideal I='+','.join(map(str,equations))+';\nideal G=slimgb(I);if(reduce(poly(1),G)!=0){ERROR("Unit control");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Original equation");}}print("WEIGHTED_TOP_K_OPEN_UNIT_PASS");quit;\n';Path('work/1873_weighted_top_K.sing').write_text(script);Path('work/1873_unit_weights.json').write_text(json.dumps({'initial_degree_score':initial,'final_degree_score':current,'coordinate_parameter_weights':weights,'source_unit_contents_removed':contents,'inverse_transform_every_coefficient_verified':True,'scope':'Invertible coordinate rescaling on xyz!=0,v0=1,v1!=0 ONLY;NO exclusion assertion.'},indent=2)+'\n');print('UNIT_WEIGHTS_EXACT_INPUT_PASS',current,'weights',weights,flush=True)
