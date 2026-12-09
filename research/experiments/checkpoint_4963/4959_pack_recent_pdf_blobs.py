"""Incrementally pack bounded immutable PDF blobs; preserve all refs and objects."""
from pathlib import Path
import subprocess,json,shutil,time
root=Path.cwd();st=time.monotonic();git=lambda *a:subprocess.check_output(['git',*a],text=True).strip();before_refs=git('for-each-ref','--format=%(refname) %(objectname)');head=git('rev-parse','HEAD');free_before=shutil.disk_usage(root).free;assert not(root/'.git/index.lock').exists()and not(root/'.git/gc.pid').exists();ids=[];seen=set();logical=0;loose_bytes=0
for commit in git('rev-list','--max-count=35','HEAD').splitlines():
 entries=subprocess.check_output(['git','ls-tree','-z',commit,'--','as4_plan_ja_20261024_v1.pdf','as4_notes_ja_20261024_v1.pdf','as4_paper_ja_20261024_v1.pdf']).decode().split('\0')
 for entry in entries:
  if not entry:continue
  info,name=entry.split('\t');mode,kind,oid=info.split();assert kind=='blob'
  loose=root/'.git/objects'/oid[:2]/oid[2:]
  if oid in seen or not loose.is_file():continue
  seen.add(oid);size=int(git('cat-file','-s',oid))
  if logical+size>96*1024**2:continue
  ids.append({'oid':oid,'logical_bytes':size,'loose_bytes':loose.stat().st_size,'first_seen_commit':commit,'document':name});logical+=size;loose_bytes+=loose.stat().st_size
assert ids and free_before>logical+32*1024**2
manifest={'kind':'BOUNDED_INCREMENTAL_RECENT_PDF_BLOB_PACK','head_unchanged':head,'selected':ids,'selected_logical_bytes':logical,'selected_loose_bytes':loose_bytes,'free_before':free_before};Path('work/4959_recent_pdf_blob_packing_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');payload='\n'.join(r['oid']for r in ids)+'\n';result=subprocess.run(['git','pack-objects','--threads=2','--window=32','--window-memory=64m','--depth=20','--compression=6','.git/objects/pack/pack'],input=payload,text=True,capture_output=True,check=True);packid=result.stdout.strip();assert len(packid)==40 and all(c in '0123456789abcdef'for c in packid);index=root/'.git/objects/pack'/('pack-'+packid+'.idx')
with Path('work/4959_new_pdf_pack_verification.txt').open('w')as out:subprocess.run(['git','verify-pack','-v',str(index)],stdout=out,stderr=subprocess.STDOUT,check=True)
# This removes only redundant loose copies of objects already verified in packs.
subprocess.run(['git','prune-packed'],check=True);assert head==git('rev-parse','HEAD')and before_refs==git('for-each-ref','--format=%(refname) %(objectname)')
for record in ids:assert git('cat-file','-t',record['oid'])=='blob'and int(git('cat-file','-s',record['oid']))==record['logical_bytes']
manifest.update(status='PASS_BOUNDED_PDF_PACK_VERIFIED_ALL_OBJECTS_REFS_UNCHANGED',pack_id=packid,new_pack_bytes=index.with_suffix('.pack').stat().st_size,free_after=shutil.disk_usage(root).free,seconds=time.monotonic()-st);Path('work/4959_recent_pdf_blob_packing_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');print(manifest['status'],len(ids),loose_bytes,manifest['new_pack_bytes'],free_before,manifest['free_after'],manifest['seconds'],flush=True)
