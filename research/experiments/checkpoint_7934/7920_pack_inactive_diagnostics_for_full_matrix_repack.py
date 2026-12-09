from pathlib import Path
import json,gzip,hashlib,shutil,datetime
c=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert c['completed_unit_pivots_from_original_PL_root']==160 and c['active_prefix'].endswith('batch31');active=Path(c['active_prefix']+'_matrix.bin.gz');sample=json.load(open('work/7918_matrix_gzip_level_prefix_sample.json'));ratio=sample['results'][1]['compressed_bytes']/sample['results'][0]['compressed_bytes'];needed=int(active.stat().st_size*ratio)+64*1024*1024
candidates=sorted([p for p in Path('/tmp/as4-research').glob('*.json')if ('p100000'in p.name or 'p230584'in p.name or 'points'in p.name)and p.stat().st_size>100000 and not Path(str(p)+'.gz').exists()],key=lambda p:p.stat().st_size,reverse=True)
for name in ['7530_exact_lazy253_saved_source_pool.json','7554_exact_lazy230_saved_source_pool.json']:candidates.append(Path('/tmp/as4-research')/name)
manifest=Path('work/7920_inactive_diagnostics_and_pools_lossless_packing.json');records=json.loads(manifest.read_text())['records'] if manifest.exists() else []
def save():manifest.write_text(json.dumps(dict(status='LOSSLESS_PACKING_PROGRESS_OR_COMPLETE_EACH_RECLAIM_PRECEDED_BY_FULL_RAW_SHA_MATCH',active_prefix=c['active_prefix'],active_raw_sha256=c['active_raw_sha256'],estimated_new_gzip6_bytes=int(active.stat().st_size*ratio),required_free_bytes=needed,actual_free_bytes=shutil.disk_usage(active.parent).free,records=records,protected_unchanged=['rootc9c','physical261','B1','B2','L1','L2','current7613_lazy208_source_pool','all_literal_operators']),indent=2)+'\n')
for p in candidates:
 if shutil.disk_usage(active.parent).free>=needed:break
 q=Path(str(p)+'.gz');tmp=Path(str(q)+'.incomplete');assert p.is_file() and not q.exists() and not tmp.exists();h=hashlib.sha256()
 with p.open('rb')as src,tmp.open('wb')as f,gzip.GzipFile(filename='',fileobj=f,mode='wb',compresslevel=6,mtime=0)as dst:
  while b:=src.read(1024*1024):h.update(b);dst.write(b)
 hh=hashlib.sha256()
 with gzip.open(tmp,'rb')as f:
  while b:=f.read(1024*1024):hh.update(b)
 assert h.hexdigest()==hh.hexdigest();tmp.rename(q);r=dict(raw_path=str(p),packed_path=str(q),raw_bytes=p.stat().st_size,packed_bytes=q.stat().st_size,raw_sha256=h.hexdigest(),restore_command='gzip -dc '+str(q)+' > '+str(p),raw_reclaimed=False);records.append(r);save();p.unlink();r['raw_reclaimed']=True;save();print('LOSSLESS_COLD_PACK',p.name,r['raw_bytes']-r['packed_bytes'],flush=True)
save();assert shutil.disk_usage(active.parent).free>=needed,'No active matrix removed; further lossless capacity alternative required';print('CAPACITY_FOR_FULL_ACTIVE_REPACK_ADMITTED',shutil.disk_usage(active.parent).free,needed,flush=True)
p=Path('research/STATE.json');s=json.loads(p.read_text());s['last_checkpoint'].update(remote_push_pending=False,save_status='checkpoint7917_pushed_main_confirmed',last_successful_push_utc='2026-11-06T20:52:27Z',last_successful_push_commit='56e3ce3241a44ade9ddf6096d5e9e81e31e0688f',execution_status='active_lossless_cache_repack_then_next60M_batch',S21_additional_inactive_cache_lossless_manifest=str(manifest));p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
