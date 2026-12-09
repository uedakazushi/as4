import json,flint,re
from pathlib import Path
rec=json.load(open('work/314_ann3_normalized_pf.json'));vs=['t','v','x','w','y']+['u'+str(j)for j in range(4)];fc=flint.fmpq_mpoly_ctx.get(vs);loc=dict(zip(vs,fc.gens()));loc['Q']=flint.fmpq
def fp(expr):
 expr=str(expr).replace('**','^').replace(' ','');terms={};pos={v:j for j,v in enumerate(vs)}
 if expr=='0':return fc.constant(0)
 for term in re.findall(r'[+-]?[^+-]+',expr):
  co=flint.fmpq(-1 if term.startswith('-')else 1);term=term.lstrip('+-');mon=[0]*len(vs)
  for tok in term.split('*'):
   m=re.fullmatch(r'([A-Za-z][A-Za-z0-9]*)(?:\^(\d+))?',tok)
   if m:mon[pos[m[1]]]+=int(m[2]or 1)
   else:co*=flint.fmpq(tok)
  mon=tuple(mon);terms[mon]=terms.get(mon,flint.fmpq(0))+co
 return fc.from_dict(terms)

P=list(map(fp,rec['pfaffians']));G=P[0]
for p in P[1:]:G=G.gcd(p)
print('GCD',G,flush=True);PP=[p//G for p in P];print('REDUCED_TERMS',sum(len(p.to_dict())for p in PP),flush=True)
def sf(p):return '+'.join('('+str(co)+')*'+('*'.join(q+'^'+str(e)for q,e in zip(vs,mon)if e)or'1')for mon,co in p.to_dict().items())or'0'
H=list(map(fp,rec['H']));Path('work/314_ann3_normalized_reduced_data.sing').write_text('LIB "elim.lib";ring r0=0,('+','.join(vs)+'),dp;short=0;option(redSB);option(redTail);poly gcdP='+sf(G)+';ideal I='+','.join(sf(p)for p in PP)+';ideal H='+','.join(sf(h)for h in H)+';print("READY");\n');rec['common_pf_factor']=str(G);rec['reduced_pfaffians']=list(map(str,PP));Path('work/314_ann3_normalized_reduced.json').write_text(json.dumps(rec,indent=2)+'\n')
