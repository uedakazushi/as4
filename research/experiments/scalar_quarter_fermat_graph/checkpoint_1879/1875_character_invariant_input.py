import sys,json,itertools,time
sys.path.insert(0,'code')
from pathlib import Path
from flint import fmpq_mpoly_ctx
from exact_msolve_input import parse_expanded_integer_polynomial,write_native_msolve_input
src=Path('work/1860_top_K_open.sing').read_text();names=src.split('ring r=0,(')[1].split('),dp;')[0].split(',');dd=[parse_expanded_integer_polynomial(p,names) for p in src.split('ideal I=',1)[1].split(';',1)[0].split(',')];raw=[{m[:-3]:co for m,co in p.items()} for p in dd[:-3]]+[{m[:-3]:co for m,co in dd[-2].items() if m[-2]==1}]
# On v0=1, projective characters of(v1..v8)are(y,z,z,z,y,1,1,1).
rep3=[(0,1,0),(0,-1,0),(1,0,1),(1,0,-1),(-1,0,1),(-1,0,-1)]
rep1=[(0,0,1),(0,0,-1),(1,1,0),(1,-1,0),(-1,1,0),(-1,-1,0)]
def parameter_character(ee):return (2 if ee[0]%2 else 0)^(3 if ee[1]%2 else 0)^(1 if ee[2]%2 else 0)
char_unit=[(0,0,0),(0,0,1),(1,0,0),(0,1,0)]
def compress(poly,a,b):
 terms=[];character=None
 for m,co in poly.items():
  p=tuple(m[8+k]+(m[0]+m[4])*a[k]+(m[1]+m[2]+m[3])*b[k] for k in range(3));ch=parameter_character(p)
  if character is None:character=ch
  assert ch==character
  delta=char_unit[ch];q=tuple(p[k]-delta[k] for k in range(3));parity=q[0]%2;assert all(e%2==parity for e in q)
  terms.append((m[:8]+tuple(e//2 for e in q)+(parity,),co))
 mins=[min(m[8+k] for m,co in terms) for k in range(4)]
 out={m[:8]+tuple(m[8+k]-mins[k] for k in range(4)):co for m,co in terms}
 assert len(out)==len(poly)
 return out,{'character':character,'character_unit':char_unit[character],'invariant_content':mins}
best=None;start=time.monotonic()
for a,b in itertools.product(rep3,rep1):
 converted=[compress(p,a,b) for p in raw];degs=[max(sum(m) for m in p) for p,meta in converted];score=(max(degs),sum(degs),sum(abs(e) for e in a+b))
 if best is None or score<best[0]:best=(score,a,b,converted)
score,a,b,converted=best
for original,(poly,meta) in zip(raw,converted):
 recovered={}
 for m,co in poly.items():
  pp=tuple(2*(m[8+k]+meta['invariant_content'][k])+m[11]+meta['invariant_content'][3]+meta['character_unit'][k] for k in range(3));old=tuple(pp[k]-(m[0]+m[4])*a[k]-(m[1]+m[2]+m[3])*b[k] for k in range(3));recovered[m[:8]+old]=co
 assert recovered==original
out_names=['q'+str(j) for j in range(1,9)]+['X','Y','Z','T'];ctx=fmpq_mpoly_ctx.get(tuple(out_names),ordering='lex');v=ctx.gens();polys=[ctx.from_dict(p) for p,meta in converted];P=polys.pop();relation=v[-1]**2-v[-4]*v[-3]*v[-2];saturation=v[0]*v[-4]*v[-3]*v[-2]*P;meta=write_native_msolve_input('work/1875_invariant_f4sat.in',out_names,polys+[relation,saturation],469762049)
cc=fmpq_mpoly_ctx.get(tuple(out_names+['u','h','t']),ordering='lex');vv=cc.gens();conv=lambda pp:cc.from_dict({m+(0,0,0):co for m,co in pp.to_dict().items()});equations=[conv(p) for p in polys]+[conv(relation),vv[-3]*vv[8]*vv[9]*vv[10]-1,vv[-2]*conv(P)-1,vv[-1]*vv[0]-1];script='ring r=0,('+','.join(out_names+['u','h','t'])+'),dp;\nideal I='+','.join(map(str,equations))+';\nideal G=slimgb(I);if(reduce(poly(1),G)!=0){ERROR("Unit control");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Original equation");}}print("INVARIANT_TOP_K_UNIT_PASS");quit;\n';Path('work/1875_invariant_top_K.sing').write_text(script)
record={'status':'exact_input_transformation_verified','score':score,'v1_v5_unit_exponents':a,'v2_v3_v4_unit_exponents':b,'equation_character_contents':[meta for p,meta in converted],'invariants':'X=x²,Y=y²,Z=z²,T=xyz,T²=XYZ','every_source_inverse_monomial_substitution_exact':True,'scope':'Allxyznonzero,v0=1,v1nonzero. Quotient cover surjective over algebraicallyclosedchar0:choosex²=X,y²=Y,z=T/(xy). NO rank6 exclusion asserted.'};Path('work/1875_character_invariant_input.json').write_text(json.dumps(record,indent=2)+'\n');print('INVARIANT_INPUT_PASS','score',score,'representatives',a,b,'raw_degrees',[max(sum(m) for m in p) for p in raw],'new_degrees',[max(sum(m) for m in p) for p,meta in converted],'seconds',time.monotonic()-start,flush=True)
