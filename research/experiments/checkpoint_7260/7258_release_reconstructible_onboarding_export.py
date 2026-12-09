from pathlib import Path
import os,stat,hashlib,json,subprocess,tarfile,gzip,shutil,time,datetime
root=Path('.').resolve();cache=root/'build/onboarding-runu7t2c';assert cache.is_dir()and not cache.is_symlink()and not(cache/'.git').exists();assert cache.parent==root/'build'and cache.name.startswith('onboarding-');start=time.monotonic()
def active_cwds():
 hits=[]
 for p in Path('/proc').iterdir():
  if not p.name.isdigit():continue
  try:cwd=Path(os.readlink(p/'cwd'))
  except OSError:continue
  if cwd==cache or cache in cwd.parents:hits.append(int(p.name))
 return hits
assert not active_cwds();prefix=str(cache.relative_to(root));pinned=[]
for directory in ['research_inputs','certificates']:
 for p in (root/directory).glob('*.json'):
  if prefix in p.read_text():pinned.append(str(p.relative_to(root)))
assert not pinned,pinned;assert not subprocess.check_output(['git','ls-files','--',prefix],text=True).strip();head=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip();reachable={line.split()[0]for line in subprocess.check_output(['git','rev-list','--objects',head],text=True).splitlines()};records=[];directories=[];total=0
for current,dirs,files in os.walk(cache,followlinks=False):
 rel_dir=Path(current).relative_to(cache);directories.append(str(rel_dir))
 for name in dirs+files:
  assert name not in {'.git','.aws','.ssh','.codex','.env'},name
  assert not(Path(current)/name).is_symlink(),'Unexpected symlink in temporary export'
 for name in files:
  p=Path(current)/name;s=p.stat();assert stat.S_ISREG(s.st_mode);blob=hashlib.sha1(b'blob '+str(s.st_size).encode()+b'\0');sha=hashlib.sha256()
  with p.open('rb')as f:
   while b:=f.read(1<<20):blob.update(b);sha.update(b)
  assert p.stat().st_size==s.st_size and p.stat().st_mtime_ns==s.st_mtime_ns
  oid=blob.hexdigest();records.append(dict(path=str(p.relative_to(cache)),bytes=s.st_size,mode=stat.S_IMODE(s.st_mode),mtime_ns=s.st_mtime_ns,sha256=sha.hexdigest(),git_blob=oid if oid in reachable else None));total+=s.st_size
records.sort(key=lambda r:r['path']);delta=Path('work/7258_onboarding_export_delta.tar.gz');assert not delta.exists();extras=[r for r in records if not r['git_blob']]
with gzip.GzipFile(str(delta),'wb',mtime=0,compresslevel=3)as z:
 with tarfile.open(fileobj=z,mode='w')as tar:
  for r in extras:tar.add(cache/r['path'],arcname=r['path'],recursive=False)
assert delta.stat().st_size<32*(1<<20),('delta too large; no deletion authorized by this script',delta.stat().st_size)
# Independently regenerate every immutable file from reachable Git blobs into hashes.
proc=subprocess.Popen(['git','cat-file','--batch'],stdin=subprocess.PIPE,stdout=subprocess.PIPE);assert proc.stdin and proc.stdout;regenerated={};unique={}
for r in records:
 if r['git_blob']:unique.setdefault(r['git_blob'],r)
for oid,r in unique.items():
 proc.stdin.write((oid+'\n').encode());proc.stdin.flush();header=proc.stdout.readline().decode().strip().split();assert header==[oid,'blob',str(r['bytes'])],header;h=hashlib.sha256();left=r['bytes']
 while left:
  b=proc.stdout.read(min(left,1<<20));assert b;h.update(b);left-=len(b)
 assert proc.stdout.read(1)==b'\n'and h.hexdigest()==r['sha256'];regenerated[oid]=h.hexdigest()
proc.stdin.close();assert proc.wait()==0
extra_map={r['path']:r for r in extras};seen=set()
with tarfile.open(delta,'r:gz')as tar:
 for member in tar:
  assert member.isfile()and member.name in extra_map and member.name not in seen;seen.add(member.name);f=tar.extractfile(member);assert f;h=hashlib.file_digest(f,'sha256').hexdigest();assert h==extra_map[member.name]['sha256']
assert seen==set(extra_map)
with gzip.open(delta,'rb')as z:
 while z.read(1<<20):pass
for r in records:assert(r['git_blob']and regenerated[r['git_blob']]==r['sha256'])or r['path']in seen
manifest=dict(status='ALL_TEMPORARY_EXPORT_FILE_CONTENTS_FULLY_REGENERATED_FROM_REACHABLE_GIT_AND_DELTA_ARCHIVE_TO_HASHES_BEFORE_DELETION',cache=prefix,git_head=head,files=records,directories=directories,delta_archive=str(delta),delta_archive_sha256=hashlib.file_digest(delta.open('rb'),'sha256').hexdigest(),total_original_regular_bytes=total,git_files=sum(bool(r['git_blob'])for r in records),delta_files=len(extras),delta_bytes=delta.stat().st_size,all_file_contents_regenerated_and_SHA256_matched=True,physical_second_tree_not_written=True,full_delta_gzip_CRC_checked=True,formal_fixed_input_or_certificate_references=pinned,restoration='Create only directories and files listed in manifest. For git_blob files: git cat-file blob OID into relative path. Extract delta.tar.gz tosame root. Apply recorded modes/mtime. All individual filecontents independently regenerated+hashed before deleting export; no new branch/ref required becauseeveryGitblob reachable from recordedmainHEAD.')
Path('work/7258_onboarding_export_regeneration_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');assert subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()==head and not active_cwds();before=os.statvfs(root);free_before=before.f_bavail*before.f_frsize;shutil.rmtree(cache);after=os.statvfs(root);free_after=after.f_bavail*after.f_frsize;report=dict(status='RECONSTRUCTIBLE_UNUSED_ONBOARDING_EXPORT_REMOVED_AFTER_ALL_FILE_CONTENTS_REGENERATED_FROM_GIT_AND_DELTA',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),cache=prefix,apparent_removed_bytes=total,observed_free_bytes_before=free_before,observed_free_bytes_after=free_after,observed_free_increase=free_after-free_before,manifest='work/7258_onboarding_export_regeneration_manifest.json',delta_archive=str(delta),delta_bytes=delta.stat().st_size,all_file_content_hashes_regenerated=True,formal_fixed_inputs_untouched=True,canonical_repository_source_untouched=True,seconds=time.monotonic()-start);Path('work/7258_reconstructible_export_release_report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report),flush=True)
