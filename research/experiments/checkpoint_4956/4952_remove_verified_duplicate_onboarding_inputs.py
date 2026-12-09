from pathlib import Path
import os,json,hashlib,shutil,time
root=Path.cwd();manifest=json.loads((root/'work/4951_exact_duplicate_onboarding_inputs_inventory.json').read_text());folders={str((root/rec['copy']).parents[len(Path(rec['copy']).parts)-3])for rec in manifest['files']};copydirs=sorted({root/Path(rec['copy']).parts[0]/Path(rec['copy']).parts[1]for rec in manifest['files']});active=[]
for proc in Path('/proc').iterdir():
 if not proc.name.isdigit():continue
 for entry in [proc/'cwd']+list((proc/'fd').glob('*')):
  try:resolved=os.readlink(entry)
  except(OSError,PermissionError):continue
  if any(resolved==str(d)or resolved.startswith(str(d)+'/')for d in copydirs):active.append([proc.name,str(entry),resolved])
assert not active,active
before=shutil.disk_usage(root).free;deleted=[];cache={};st=time.monotonic();log=root/'work/4952_exact_duplicate_onboarding_inputs_cleanup_verified.json'
for rec in manifest['files']:
 rel=Path(rec['copy']);assert rel.parts[0]=='build'and rel.parts[1].startswith('onboarding-')and rel.parts[2]=='research_inputs';source=root/rec['retained_source'];target=root/rel;assert not source.is_symlink()and not target.is_symlink()
 if str(source)not in cache:cache[str(source)]=hashlib.file_digest(source.open('rb'),'sha256').hexdigest()
 assert cache[str(source)]==rec['sha256']and hashlib.file_digest(target.open('rb'),'sha256').hexdigest()==rec['sha256'];assert source.stat().st_size==target.stat().st_size==rec['bytes'];target.unlink();deleted.append(rec['copy'])
 if len(deleted)%100==0:log.write_text(json.dumps({'status':'IN_PROGRESS_EXACT_DUPLICATE_COPY_CLEANUP','deleted':deleted,'retained_input_sources_unchanged':True},indent=2)+'\n')
after=shutil.disk_usage(root).free;report={'status':'PASS_REMOVED_ONLY_SHA_VERIFIED_EXACT_GENERATED_INPUT_COPIES_WITH_RESTORE_MANIFEST','inventory':'work/4951_exact_duplicate_onboarding_inputs_inventory.json','restore_script':'work/4952_restore_exact_duplicate_onboarding_inputs.py --restore','all_retained_permanent_input_sources_unchanged':True,'active_copy_processes':active,'deleted':deleted,'deleted_files':len(deleted),'copied_bytes_removed':sum(r['bytes']for r in manifest['files']),'free_bytes_before':before,'free_bytes_after':after,'seconds':time.monotonic()-st};log.write_text(json.dumps(report,indent=2)+'\n');print(report['status'],len(deleted),before,after,report['seconds'],flush=True)
