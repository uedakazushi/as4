from pathlib import Path
import hashlib,gzip,json,datetime
records=[]
for name in ['7570_lazy230_rawdegree6_p1000000007.json','7570_lazy230_rawdegree6_p1000000009.json']:
 p=Path('/tmp/as4-research')/name;q=Path(str(p)+'.gz')
 def digest(f):
  h=hashlib.sha256()
  while b:=f.read(1024*1024):h.update(b)
  return h.hexdigest()
 with p.open('rb') as f:a=digest(f)
 with gzip.open(q,'rb') as f:b=digest(f)
 assert a==b
 records.append(dict(raw_path=str(p),packed_path=str(q),raw_bytes=p.stat().st_size,packed_bytes=q.stat().st_size,raw_sha256=a,restore_command='gzip -dc '+str(q)+' > '+str(p)))
 p.unlink()
Path('work/7873_duplicate_cold_GF_JSON_lossless_reclamation.json').write_text(json.dumps(dict(status='PASS_ALL_ORIGINAL_BYTES_PRESERVED_IN_EXISTING_GZIP_FULL_RAW_SHA_EQUAL',records=records),indent=2)+'\n')
p=Path('research/STATE.json');s=json.loads(p.read_text());z=s['last_checkpoint'];z.update(remote_push_pending=False,save_status='checkpoint7872_pushed_main_confirmed',last_successful_push_utc='2026-11-06T20:02:48Z',last_successful_push_commit='c345904e03acbe77cdac4c7221e450f72174c241');p.write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(records,indent=2))
