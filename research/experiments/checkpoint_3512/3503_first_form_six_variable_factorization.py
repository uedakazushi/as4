from pathlib import Path
import json,gzip,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3501_eight_variable_reduced_model.json.gz').read_bytes()));old=fmpq_mpoly_ctx.get(tuple(['v'+str(j)for j in D['remaining_variables']]+['x','y','t']),ordering='lex');ctx=fmpq_mpoly_ctx.get(('hh','v4','v5','uu','v7','v9','x','y','t'),ordering='lex');h,v4,v5,u,v7,v9,x,y,t=ctx.gens();V={1:2*h*((y-2*h)*v4-t*v5+u),3:(y-2*h)*v4-2*u,4:v4,5:v5,6:t*v5-u,7:v7,8:h*u,9:v9};subs=[V[j]for j in D['remaining_variables']]+[x,y,t];quads=[fmpq_mpoly(q,old)for q in D['quadrics']];out=[];origins=[];seen=set()
for i,q in enumerate(quads):
 qq=q.compose(*subs)
 if not qq:continue
 content=qq.term_content();qq=qq//content;qq=qq/qq.leading_coefficient();key=str(qq)
 if key not in seen:seen.add(key);out.append(qq);origins.append({'original_quad_index':i,'monomial_content':str(content)})
 if i in [161,74]:print('KEY_QUAD',i,qq,flush=True)
print('SIX_VARIABLE_MODEL',len(out),'MINTERMS',sorted(map(len,out))[:20],time.monotonic()-st,flush=True)
D2={'status':'POLYNOMIAL_SIX_VARIABLE_CONSTRUCTION_CANDIDATE_NOT_GENERIC_PF_PROOF','variables':['hh','v4','v5','uu','v7','v9'],'eight_coordinate_expressions':{str(k):str(v)for k,v in V.items()},'source_denominator':D['denominator'],'quadrics':list(map(str,out)),'origins':origins,'seconds':time.monotonic()-st};Path('work/3503_six_variable_model.json.gz').write_bytes(gzip.compress(json.dumps(D2).encode()));
for i in sorted(range(len(out)),key=lambda j:len(out[j]))[:8]:print('SMALL',i,'SOURCE',origins[i]['original_quad_index'],out[i],flush=True)
