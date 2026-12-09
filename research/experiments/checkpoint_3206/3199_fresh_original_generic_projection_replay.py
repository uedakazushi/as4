from pathlib import Path
prefix=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_generic_seven_plane_recognition.py').read_text().split('xi,eta,t,rho=s.symbols(')[0]
exec(compile(prefix,'fresh_original_source_622_prefix','exec'))
import pickle
from importlib import import_module
sys.path.insert(0,'work');codec=import_module('2977_native_polynomial_binary');LP,lzero,lone,dec=make_DLC_Laurent_space(ctx);wp=Path('work/3195_portable_generic_prefix_and_projection_witness.json.gz');assert hashlib.sha256(wp.read_bytes()).hexdigest()=='53d9be5c15aa0559b6d7b44a67e13e512a91aeb960f03553b60efe1724b64e88'
with gzip.open(wp,'rt')as st:pw=json.load(st)
sources=[]
for ix,p in base['native']['sources']:
 ep=int(p.term_content().monoms()[0][-1]);sources.append(LP(p//g[-1]**ep))
for record in w['old_cubic_rows']:
 c=dec(record)
 for j in range(12):sources.append(c*LP(g[j]))
sources.extend(LP(p)for p in extra);assert len(sources)==700;digest=hashlib.sha256()
for r in sources:
 enc=r.encode();assert enc.pop('localized_parameter_shifts')==[0,0,0];digest.update(json.dumps(enc,sort_keys=True).encode())
assert digest.hexdigest()==pw['source700_sha256'];basis=[];pivots=pw['prefix_pivots']
def scalar(record):
 q=dec(record);assert all(not any(m[:12])for m in q.p.monoms());return q
def value(r,p):
 if p['kind']=='coordinate':return r.coefficient(tuple(p['monomial']))
 assert p['kind']=='functional';return sum((scalar(q)*r.coefficient(tuple(m))for m,q in p['weights']),lzero)
for i,n in enumerate(pw['basis_DAG']):
 if n['origin']=='verified_original_Pfaffian_block_seed':
  assert i==n['seed_index']and i<464;f=base['F'][i];r=LP(f.p,f.x,f.e-base['K'])
 else:
  assert n['origin']=='source';r=sources[n['source']]
  for j,q in n['reductions']:assert 0<=j<i;r=r-scalar(q)*basis[j]
  if 'unit_normalization'in n:co=scalar(n['unit_normalization']);assert co.unit();r=r*co
 assert not(value(r,pivots[i])-lone);basis.append(r)
 if i%100==0:print('FRESH_PORTABLE_ORIGINAL594_BASIS',i,time.monotonic()-start,flush=True)
assert len(basis)==594;print('FRESH_PORTABLE_ORIGINAL700_AND594_DAG_PASS',time.monotonic()-start,flush=True)
raw17=base['decode'](v['witness']['expected_cubic']).p;selected=pw['initial_selected_source_indices'];forms=pw['target_forms'];targets_indices=[0,1,2,3,4,8,9];jobs=[]
for i in selected:
 d=pw['source_pool_descriptors'][i]
 if d['kind']=='old700_source':r=sources[d['index']]
 else:assert d['kind']=='newraw17_times_variable';r=LP(raw17*g[d['index']])
 jobs.append(('source',i,r,pw['expected_projected_sources'][str(i)]))
for j in targets_indices:jobs.append(('target',j,LP(base['native']['SS']*fmpq_mpoly(forms[j],ctx)),pw['expected_projected_targets'][str(j)]))
projected=[]
for i,(kind,index,r,expected)in enumerate(jobs):
 for k,p in enumerate(pivots):
  c=value(r,p)
  if c:r=r-c*basis[k]
 assert not(r-dec(expected)),(kind,index);projected.append(r)
 if i%5==0 or i==len(jobs)-1:print('FRESH_ORIGINAL_PROJECTED_ROW_MATCH',i,kind,index,len(r.p),time.monotonic()-start,flush=True)
report={'status':'PASS_FRESH_ORIGINAL700_594_DAG_AND_ALL_SELECTED49_PLUS7_TARGET_PROJECTIONS','source700_sha256':digest.hexdigest(),'portable_witness_sha256':hashlib.sha256(wp.read_bytes()).hexdigest(),'original_kernel_identities':792,'original_Pfaffians':495,'global_cubics':17,'global_quartics':13,'original_unit_basis_rows':594,'projected_selected_sources':49,'projected_original_P_times_plane_targets':7,'only_parameter_units':['xi','eta','D','L','C'],'Gaussian_generic_field_membership_replayed':False,'all_closed_parameter_necessity_proved':False,'seconds':time.monotonic()-start};Path('work/3199_fresh_original_generic_projection_replay.json').write_text(json.dumps(report,indent=2)+'\n')
with gzip.open('work/3199_fresh_original_projected_rows.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(report,st,protocol=5)
 for r in projected:pickle.dump((codec.pack_polynomial(r.p),r.x,r.e,r.loc),st,protocol=5)
 pickle.dump({'complete':True},st,protocol=5)
print(report['status'],time.monotonic()-start,flush=True)
