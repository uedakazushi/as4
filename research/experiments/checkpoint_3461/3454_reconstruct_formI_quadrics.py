from pathlib import Path
import json,gzip,sympy as s,time
from sympy.polys.modulargcd import _integer_rational_reconstruction
st=time.monotonic();A=json.loads(gzip.decompress(Path('work/3453_formI_prime1_parity_colon_GF.json.gz').read_bytes()));B=json.loads(gzip.decompress(Path('work/3453_formI_prime2_parity_colon_GF.json.gz').read_bytes()));T=json.loads(gzip.decompress(Path('work/3452_formI_parity_colon_GF.json.gz').read_bytes()));p,q=A['prime'],B['prime'];pq=p*q;iv=pow(p,-1,q);small=T['prime'];v=s.symbols('v0:12');blocks=[];missing=0
for aa,bb,tt in zip(A['records'],B['records'],T['records']):
 assert aa['parity']==bb['parity']==tt['parity'];assert len(aa['quadrics'])==len(bb['quadrics'])==len(tt['quadrics']);quads=[]
 for ar,br,tr in zip(aa['quadrics'],bb['quadrics'],tt['quadrics']):
  a={tuple(m):c for m,c in ar};b={tuple(m):c for m,c in br};t={tuple(m):c for m,c in tr};expr=0
  for mon in set(a)|set(b):
   x=a.get(mon,0);y=b.get(mon,0);n=x+p*((y-x)*iv%q);co=_integer_rational_reconstruction(n,pq,s.ZZ)
   if co is None:missing+=1;continue
   c=s.QQ.to_sympy(co);assert int(c.p)*pow(int(c.q),-1,small)%small==t.get(mon,0);i,j=mon;expr+=c*v[i]*v[j]
  quads.append(str(s.expand(expr)))
 blocks.append({'parity':aa['parity'],'quadrics':quads,'pivot_source_indices':aa['pivot_source_indices'],'component_monomials':aa['component_monomials'],'source_keys':aa['source_keys'],'source_exact_scales':aa['source_exact_scales']})
out={'status':'THREE_PRIME_AGREE_QQ_QUADRIC_PROPOSALS_NOT_SOURCE_IDENTITY_PROOF','missing_reconstructions':missing,'blocks':blocks,'seconds':time.monotonic()-st};Path('work/3454_formI_quadrics_QQ_proposals.json').write_text(json.dumps(out,indent=2)+'\n');print('PROPOSALS',len(blocks),sum(len(b['quadrics'])for b in blocks),'missing',missing,time.monotonic()-st,flush=True)
