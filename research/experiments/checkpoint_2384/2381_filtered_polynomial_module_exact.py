"""Exact QQ coefficient reconstruction after bounded-module discovery."""
from pathlib import Path
import os
os.environ['FILTERED_MODULE_DEGREE']='8'
src=Path('work/2380_filtered_polynomial_module_probe.py').read_text()
exec(compile(src[:src.index('E,rank=')],'work/2380_exact_setup','exec'))
from flint import fmpq_mat,fmpq_mpoly_ctx
gp=[-31684,0,20217,0,-5574,0,625]
assert s.expand((T-4)*(625*T*T-3074*T+7921)-sum(c*t**j for j,c in enumerate(gp)))==0
exact_targets=[]
for target in target_dicts:
 out={}
 for (i,e),c in target.items():
  for k,a in enumerate(gp):
   if a:out[(i,e+k)]=out.get((i,e+k),fmpq(0))+c*a
 exact_targets.append({m:c for m,c in out.items()if c})
E,rank=nmod_mat([row(q)for q in sources],p).rref();cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];del E
lookup_cc={monomials[j]:k for k,j in enumerate(cc)}
def restricted(q,modular=False):
 out=[0]*rank
 for m,c in q.items():
  if m in lookup_cc:out[lookup_cc[m]]=int(c.numerator)*pow(int(c.denominator),-1,p)%p if modular else c
 return out
order=sorted(range(len(sources)),key=lambda j:len(sources[j]));ET,rank2=nmod_mat([restricted(sources[j],True)for j in order],p).transpose().rref();assert rank2==rank
selected=[order[next(j for j in range(ET.ncols())if ET[k,j])]for k in range(rank)];del ET
print('QQ_FILTERED_COEFFICIENT_MATRIX_PIVOTS_READY',rank,'SECONDS',time.monotonic()-start,flush=True)
QB=fmpq_mat([restricted(sources[j])for j in selected]).transpose();QT=fmpq_mat([restricted(q)for q in exact_targets]).transpose()
print('QQ_FILTERED_DIXON_MATRIX_READY','SECONDS',time.monotonic()-start,flush=True)
X=QB.solve(QT,algorithm='dixon');assert QB*X==QT;del QB,QT
print('QQ_FILTERED_DIXON_SOLVED','SECONDS',time.monotonic()-start,flush=True)
cx=fmpq_mpoly_ctx.get(('equation','t'),ordering='lex');native=[cx.from_dict(q)for q in source_dicts];gen=cx.gens()[1];identities=[];bits=0
for h,target in enumerate(exact_targets):
 answer=cx.constant(0);terms=[]
 for k,j in enumerate(selected):
  co=X[k,h]
  if co:
   source,power=divmod(j,D+1);answer+=native[source]*gen**power*co;terms.append([source,power,str(co)]);bits=max(bits,abs(int(co.numerator)).bit_length(),int(co.denominator).bit_length())
 assert answer==cx.from_dict(target),('FULL_ORIGINAL_FILTERED_MATRIX_IDENTITY',h)
 identities.append(terms);print('FULL_QQ_T_FILTERED_ALL_EQUATION_IDENTITY_PASS',h,'TERMS',len(terms),'MAXCOEFBITS',bits,'SECONDS',time.monotonic()-start,flush=True)
report={'status':'PASS','scope':'EXACT full216equation QQ[t] regular-representation identities for allthree filtered A targets. Reduction dependencies original QQ[t] syzygies/boundary/highest-degree matches replayed in2373. Generic only.','parameter_multiplier':'(t²-4)*(625t⁴-3074t²+7921)','source_parameter_degree':D,'sources':len(sources),'rank':rank,'cache_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'identities':identities,'max_coefficient_bits':bits,'elapsed_seconds':time.monotonic()-start}
raw=json.dumps(report,separators=(',',':')).encode();out=Path('work/2381_filtered_polynomial_module_exact.json.gz');out.write_bytes(gzip.compress(raw,9,mtime=0));print('PASS ALL_THREE_GENERIC_A_NECESSITIES_EXACT_QQ_T','GZIP_BYTES',out.stat().st_size,flush=True)
