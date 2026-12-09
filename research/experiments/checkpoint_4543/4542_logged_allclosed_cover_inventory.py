from pathlib import Path
import sys,json,gzip,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from discriminant_curve_small_model import small_model_sources
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('qq',));o=fmpq_poly([1]);factors={};count=0

def poly(s):
 p=fmpq_mpoly(s,pc);cs={int(m[0]):c for m,c in p.to_dict().items()};return fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs,default=0)+1)])
def key(p):p=p/p.leading_coefficient();return tuple(map(str,p.coeffs()))
def include(p,source):
 global count
 assert p;count+=1
 if p.degree()<=0:return
 co,fs=p.factor()
 for f,e in fs:
  k=key(f);factors.setdefault(k,{'polynomial':f/f.leading_coefficient(),'sources':set()})['sources'].add(source)
for degree in range(2,8):
 log=Path('work/4540_d'+str(degree)+'_replay_bad_polynomials.txt')
 for line in log.read_text().splitlines():include(poly(line),'d'+str(degree)+'_actual_native_division_or_pivot')
 data=json.loads(gzip.decompress(Path('work/4526_commutative_vectors/d'+str(degree)+'_coordinates.json.gz').read_bytes()))
 unique={tuple(row['d'])for row in data['coordinates']}
 for cs in unique:include(fmpq_poly(list(map(fmpq,cs))),'d'+str(degree)+'_coordinate_denominator')
 print('LOGGED_FACTORS',degree,'calls',count,'unique',len(factors),time.monotonic()-st,flush=True)
small=json.load(open('work/4531_small_model_literal.json'))
for r in small['identities']:include(poly(r['common_denominator']),'small_model_literal_identity_denominator')
raw=json.load(open('work/4508_discriminant_mu3_sources.json'));ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));ds={'context':ctx,'Q':[fmpq_mpoly(s,ctx)for s in raw['Q']],'P':fmpq_mpoly(raw['P'],ctx),'Pf':[fmpq_mpoly(s,ctx)for s in raw['Pf']]};sd=small_model_sources(ds,small['conics']);dst=sd['context'];q,s,f,z=dst.gens();mons=[]
import itertools
for ix in itertools.combinations_with_replacement(range(3),3):
 m=dst.constant(1)
 for j in ix:m=m*[s,f,z][j]
 mons.append(m)
for ix in small['source_basis_keys']:
 if ix<150:prior=ds['Q'][ix//10].compose(q,*sd['W'])*mons[ix%10]
 else:j,k=divmod(ix-150,3);prior=ds['Pf'][j].compose(q,*sd['W'])*[s,f,z][k]
 h,rem=divmod(prior,sd['sources'][ix]);assert not rem and h and all(not any(m[1:])for m in h.to_dict());include(poly(str(h)),'small_model_source_normalization')
h,rem=divmod(ds['P'].compose(q,*sd['W']),sd['P']);assert not rem;include(poly(str(h)),'small_model_P_normalization')
for p,mon in zip(sd['conics'],[(2,0,0),(0,2,0)]):
 cs={int(m[0]):c for m,c in p.to_dict().items()if m[1:]==mon};include(fmpq_poly([cs.get(j,fmpq(0))for j in range(max(cs)+1)]),'small_model_no_infinity_leading_coefficient')
reciprocal=[]
for k,r in factors.items():
 p=r['polynomial']
 if p[0]and key(fmpq_poly(list(reversed(p.coeffs()))))in factors:reciprocal.append(p)
records=[{'degree':r['polynomial'].degree(),'coefficients':list(k),'sources':sorted(r['sources'])}for k,r in factors.items()];rr=[{'degree':p.degree(),'coefficients':list(key(p))}for p in reciprocal];result={'status':'LOGGED_ALL_DIVISIONS_FACTOR_INVENTORY_NOT_YET_ADOPTED_ALLCLOSED_THEOREM','all_distinct_factors':records,'reflected_cover_remaining_factors':rr,'squarefree_bad_degree':sum(r['degree']for r in records),'reciprocal_gcd_squarefree_degree':sum(r['degree']for r in rr),'literal_Bezout_needed_for_cover':True,'seconds':time.monotonic()-st};Path('work/4542_logged_allclosed_cover_inventory.json').write_text(json.dumps(result,indent=2)+'\n');print('REMAINING_RECIPROCAL_BAD_FACTORS',rr,flush=True);print('DONE',time.monotonic()-st,flush=True)
