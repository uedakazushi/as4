"""Bounded projective S21-image search modulo a cubic at two prime embeddings.
Modular matches are candidates only; full QQ/K identities remain mandatory.
"""
from pathlib import Path
from flint import nmod_poly
from itertools import product
import json,time,resource
resource.setrlimit(resource.RLIMIT_AS,(768*1024**2,768*1024**2));start=time.monotonic();fresh=json.load(open('work/8330_current_quadratic_row_numerators.json'));by={r['source']:r for r in fresh['records']if r['word']==17592186175744};SF=[[(1,0,1)],[(0,1,1)],[(0,1,1),(0,0,-2)],[(0,1,1),(0,0,-4)],[(2,0,1),(1,1,-1),(1,0,2),(0,0,1)],[],[],[(1,1,1),(0,1,5),(1,0,-6),(0,0,6)],[(1,1,5),(0,1,1),(1,0,6),(0,0,-6)]];indices=[1,2,3,4,7,8];bound=16;contexts=[];target_keys=None
for p in [1009,1291]:
 root=next(a for a in range(2,p)if pow(a,3,p)==1)
 def evaluate(terms):
  degree=max(b for a,b,c in terms);out=[0]*(degree+1)
  for a,b,c in terms:out[b]=(out[b]+int(c)*pow(root,a,p))%p
  return nmod_poly(out,p)
 modulus=evaluate(by[1419]['N']);assert modulus.degree()==3;gens=[evaluate(SF[i])%modulus for i in indices];powers=[]
 for g in gens:
  d,iv,z=g.xgcd(modulus);assert d==nmod_poly([1],p)
  powers.append({e:(g if e>=0 else iv).pow_mod(abs(e),modulus)for e in range(-bound,bound+1)})
 targets={key:evaluate(record['N'])%modulus for key,record in by.items()if key not in [178,1419]}
 targets={key:P for key,P in targets.items()if P and P.gcd(modulus).degree()==0}
 if target_keys is None:target_keys=set(targets)
 else:target_keys&=set(targets)
 known=[2,-1,1,0,-2,1];synthetic=nmod_poly([2+3*root],p)
 for j,e in enumerate(known):synthetic=synthetic*powers[j][e]%modulus
 targets[999999]=synthetic

 for T in targets.values():assert T.gcd(modulus).degree()==0
 contexts.append(dict(p=p,root=root,F=modulus,powers=powers,targets=targets))
def normal(ctx,P):
 p=ctx['p'];v=[int(P[j])for j in range(3)];a=next(n for n in v if n);iv=pow(a,-1,p);return tuple(n*iv%p for n in v)
def half(ctx,exps,offset,negative=False):
 p=ctx['p'];F=ctx['F'];P=nmod_poly([1],p)
 for j,e in enumerate(exps):P=P*ctx['powers'][offset+j][-e if negative else e]%F
 return P
baby={}
for es in product(range(-bound,bound+1),repeat=3):
 key=tuple(v for ctx in contexts for v in normal(ctx,half(ctx,es,0)))
 baby.setdefault(key,[]).append(es)
print('PROJECTIVE_UNIT_BABY',len(baby),flush=True);matches=[]
for es in product(range(-bound,bound+1),repeat=3):
 inverse=[half(ctx,es,3,True)for ctx in contexts]
 for target in sorted(target_keys|{999999}):
  key=tuple(v for ctx,P in zip(contexts,inverse)for v in normal(ctx,ctx['targets'][target]*P%ctx['F']))
  for left in baby.get(key,[]):
   exponent=left+es;matches.append(dict(source=target,S21_indices=indices,exponents=exponent,heuristic_score=sum(abs(e)for e in exponent)))
 if time.monotonic()-start>90:raise RuntimeError('90sec bounded modular S-unit search')
assert any(row['source']==999999 and list(row['exponents'])==[2,-1,1,0,-2,1]for row in matches),'known projective S21 product was not recovered'
matches.sort(key=lambda r:(r['heuristic_score'],max(abs(e)for e in r['exponents']),r['source']))
Path('work/8343_all_source_projective_unit_MITM_candidates.json').write_text(json.dumps(dict(status='BOUNDED_TWO_PRIME_PROJECTIVE_S21_IMAGE_MATCHES_REQUIRE_FULL_QQ_LIFT',input_raw_sha256=fresh['input_raw_sha256'],word=17592186175744,prime_embeddings=[dict(p=c['p'],kappa=c['root'])for c in contexts],exponent_bound=bound,baby_keys=len(baby),matches=[r for r in matches if r['source']!=999999],synthetic_positive_matches=[r for r in matches if r['source']==999999],actual_targets=len(target_keys),seconds=time.monotonic()-start,matrix_operation_applied=False),indent=2)+'\n');print('PROJECTIVE_S21_UNIT_MATCHES',len(matches),time.monotonic()-start,flush=True)
