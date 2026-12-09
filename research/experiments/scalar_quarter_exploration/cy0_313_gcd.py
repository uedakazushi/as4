import json,flint,re
from pathlib import Path
rec=json.load(open('work/313_delta_nonzero_pf.json'));vs=['t','w','x']+['u'+str(j)for j in range(4)];fc=flint.fmpq_mpoly_ctx.get(vs);loc=dict(zip(vs,fc.gens()));loc['Q']=flint.fmpq
def fp(v):
 v=re.sub(r'(?<![A-Za-z0-9_*])(\d+)/(\d+)',r'Q(\1,\2)',str(v).replace('^','**'));q=eval(v,{'__builtins__':{}},loc);return q if isinstance(q,flint.fmpq_mpoly)else fc.constant(q)
P=list(map(fp,rec['pfaffians']));G=P[0]
for p in P[1:]:G=G.gcd(p)
print('GCD',G,flush=True);PP=[p//G for p in P];print('REDUCED_TERMS',sum(len(p.to_dict())for p in PP),flush=True)
def sf(p):return '+'.join('('+str(co)+')*'+('*'.join(q+'^'+str(e)for q,e in zip(vs,mon)if e)or'1')for mon,co in p.to_dict().items())or'0'
H=list(map(fp,rec['H']));Path('work/313_delta_nonzero_reduced_data.sing').write_text('LIB "elim.lib";ring r0=0,('+','.join(vs)+'),dp;short=0;option(redSB);option(redTail);poly gcdP='+sf(G)+';ideal I='+','.join(sf(p)for p in PP)+';ideal H='+','.join(sf(h)for h in H)+';print("READY");\n');rec['common_pf_factor']=str(G);rec['reduced_pfaffians']=list(map(str,PP));Path('work/313_delta_nonzero_reduced.json').write_text(json.dumps(rec,indent=2)+'\n')
