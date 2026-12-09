from pathlib import Path
import os,json,hashlib,time
root=Path.cwd();st=time.monotonic();folders=sorted((root/'build').glob('onboarding-*'));active=[]
for proc in Path('/proc').iterdir():
 if not proc.name.isdigit():continue
 for entry in [proc/'cwd']+list((proc/'fd').glob('*')):
  try:path=os.readlink(entry)
  except(OSError,PermissionError):continue
  if any(path==str(d)or path.startswith(str(d)+'/')for d in folders):active.append({'pid':proc.name,'entry':str(entry),'path':path})
assert not active,active
cache={};records=[];total=0
for folder in folders:
 for copy in sorted((folder/'research_inputs').rglob('*')):
  if not copy.is_file()or copy.is_symlink():continue
  source=root/copy.relative_to(folder)
  if not source.is_file()or source.is_symlink()or source.stat().st_size!=copy.stat().st_size:continue
  key=str(source)
  if key not in cache:cache[key]=hashlib.file_digest(source.open('rb'),'sha256').hexdigest()
  actual=hashlib.file_digest(copy.open('rb'),'sha256').hexdigest()
  if actual!=cache[key]:continue
  stat=copy.stat();records.append({'copy':str(copy.relative_to(root)),'retained_source':str(source.relative_to(root)),'sha256':actual,'bytes':stat.st_size,'mode':stat.st_mode&0o777,'mtime_ns':stat.st_mtime_ns,'atime_ns':stat.st_atime_ns,'hardlinks':stat.st_nlink});total+=stat.st_size
 if total>=1024**3:break
result={'status':'READONLY_VERIFIED_EXACT_DUPLICATE_GENERATED_ONBOARDING_INPUT_COPY_INVENTORY','active_cwd_or_open_FD_under_copy_folders':active,'retained_permanent_input_sources_unchanged':True,'files':records,'exact_duplicate_bytes':total,'seconds':time.monotonic()-st};Path('work/4951_exact_duplicate_onboarding_inputs_inventory.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],len(records),total,result['seconds'],flush=True)
