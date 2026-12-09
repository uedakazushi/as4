from pathlib import Path
prefix=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_generic_seven_plane_recognition.py').read_text().split("xi,eta,t,rho=s.symbols(")[0]
exec(compile(prefix,'fresh_original_622_sources_only','exec'))
import pickle
from importlib import import_module
sys.path.insert(0,'work');codec=import_module('2977_native_polynomial_binary');LP,lzero,lone,dec=make_DLC_Laurent_space(ctx);sources=[]
for ix,p in base['native']['sources']:
 ep=int(p.term_content().monoms()[0][-1]);sources.append(LP(p//g[-1]**ep))
for record in w['old_cubic_rows']:
 c=dec(record)
 for j in range(12):sources.append(c*LP(g[j]))
sources.extend(LP(p)for p in extra);assert len(sources)==700;digest=hashlib.sha256()
for r in sources:
 enc=r.encode();assert enc.pop('localized_parameter_shifts')==[0,0,0];digest.update(json.dumps(enc,sort_keys=True).encode())
description=json.loads(Path('work/2979_source_description.json').read_text());assert digest.hexdigest()==description['source_sha256'];print('FRESH_ORIGINAL700_SOURCE_SHA_MATCH',digest.hexdigest(),time.monotonic()-start,flush=True)
with gzip.open('work/2979_native_basis609.binary.gz','rb')as st:
 header=pickle.load(st);assert header['source_sha256']==digest.hexdigest();old=[]
 for i in range(594):rec,x,e=pickle.load(st);old.append(LP(codec.unpack_polynomial(rec,ctx),x,e))
nodes=header['summary']['basis_DAG'][:594];pivots=header['summary']['pivots'][:594];basis=[]
def value(r,p):
 if p['kind']=='coordinate':return r.coefficient(tuple(p['monomial']))
 assert p['kind']=='functional';return sum((dec(q)*r.coefficient(tuple(m))for m,q in p['weights']),lzero)
for i,n in enumerate(nodes):
 if n['origin']=='verified_original_Pfaffian_block_seed':
  assert i==n['seed_index']and i<464;f=base['F'][i];r=LP(f.p,f.x,f.e-base['K'])
 else:
  assert n['origin']=='source';r=sources[n['source']]
  for j,q in n['reductions']:assert 0<=j<i;r=r-dec(q)*basis[j]
  if 'unit_normalization'in n:co=dec(n['unit_normalization']);assert co.unit();r=r*co
 assert not(r-old[i]),i;assert not(value(r,pivots[i])-lone);basis.append(r)
 if i%50==0:print('FRESH_ORIGINAL594_BASIS_ROW_MATCH',i,time.monotonic()-start,flush=True)
report={'status':'PASS_FRESH_ORIGINAL700_SOURCE_SHA_AND_ALL594_NATIVE_BASIS_ROWS','original_kernel_identities':792,'original_Pfaffians':495,'global_cubics':17,'global_quartics':13,'source_sha256':digest.hexdigest(),'replayed_basis_count':len(basis),'functional_count':sum(p['kind']=='functional'for p in pivots),'all_basis_rows_match_original_native_cache':True,'seconds':time.monotonic()-start};Path('work/3185_fresh_original_prefix594_replay.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-start,flush=True)
