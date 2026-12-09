from pathlib import Path
src=Path('work/2370_binary_filtered_A_necessity.py').read_text();exec(compile(src[:src.index("print('FILTERED_NATIVE_SOURCE_TARGETS_READY'")],'work/2370_cache_setup','exec'))
from scalar_quarter_native_pfaffians import native_pfaffians
from flint import fmpq
nf=native_pfaffians(s.Matrix(N)[:,remaining],(t,),());cx=nf['context'];gg=cx.gens();native_base=[nf['pfaffian'](tuple(ix))/fmpq(c)for ix,c in zip(sy['original_indices'],sy['normalizing_constants'])];indices={tuple(ix):j for j,ix in enumerate(sy['original_indices'])}
for k,identity in enumerate(sy['syzygies']):
 answer=cx.constant(0)
 for j,coeff in identity:answer+=native_base[j]*sum((gg[8]**e*fmpq(c)for e,c in enumerate(coeff)),cx.constant(0))
 assert not answer,k
print('CACHE_ALL_72_ORIGINAL_QQ_SYZYGIES_REPLAY_PASS',flush=True)
for k,identity in enumerate(bw['identities']):
 answer=cx.constant(0)
 for j,c in identity:
  ix,power=bw['source_metadata'][j];answer+=native_base[indices[tuple(ix)]]*gg[8]**power*fmpq(c)
 assert answer==nf['SS']*gg[[0,2,5,7][k]],k
print('CACHE_ALL_FOUR_ORIGINAL_BOUNDARY_IDENTITIES_REPLAY_PASS',flush=True)
for j,(q,raw)in enumerate(zip(normalized,native_base)):
 expected={}
 for mon,c in raw.to_dict().items():expected.setdefault(mon[:8],{})[(mon[8],)]=c
 actual={m:c for m,c in q.items()if sum(m)==4};assert set(actual)==set(expected)
 for m,c in actual.items():
  assert not c.b and not c.a.b and not c.a.a.imag;poly=B.context.from_dict(expected[m]);assert c.a.a.real==poly*c.a.a.den
print('CACHE_ALL165_ORIGINAL_HIGHEST_DEGREE_MATCHES_PASS',flush=True)
def encpoly(q):return[[int(mon[0]),str(c)]for mon,c in q.to_dict().items()]
def encbase(q):assert not q.imag;return{'n':encpoly(q.real),'d':encpoly(q.den)}
def encfield(q):return[encbase(c)for c in [q.a.a,q.a.b,q.b.a,q.b.b]]
def encpolynomial(q):return[[list(m),encfield(c)]for m,c in sorted(q.items())]
report={'status':'PREPARED_EXACT_FILTERED_MATRIX_NOT_SOLVED','scope':'Alloriginalhighestdegree,QQsyzygy,boundaryidentitydependenciesrechecked;F4lowmatrixsources72/targets3cachedfornativepolynomialsolve','sources':[encpolynomial(q)for q in sources],'targets':[encpolynomial(q)for q in targets],'basis':['1','eta','r','eta*r'],'parameter':'t','syzygy_dependency_sha256':hashlib.sha256(Path('work/2369_Bzero_polynomial_syzygies.json.gz').read_bytes()).hexdigest(),'boundary_dependency_sha256':hashlib.sha256(Path('work/2363_Bzero_polynomial_D3_witness.json.gz').read_bytes()).hexdigest(),'input_sha256':hashlib.sha256(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_bytes()).hexdigest()};raw=json.dumps(report,separators=(',',':')).encode();out=Path('work/2373_filtered_field_matrix_cache.json.gz');out.write_bytes(gzip.compress(raw,9,mtime=0));print('FILTERED_MATRIX_CACHE_READY','RAW_BYTES',len(raw),'GZIP_BYTES',out.stat().st_size,flush=True)
