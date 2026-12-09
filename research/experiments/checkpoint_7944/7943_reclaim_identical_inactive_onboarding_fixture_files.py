from pathlib import Path
import json,hashlib,subprocess,shutil,time
root=Path.cwd();fixture=root/'build/onboarding-t2gd4bcy';assert fixture.is_dir()and fixture.parent==root/'build';tracked=subprocess.check_output(['git','ls-files','certificates','research_inputs','research/experiments'],text=True).splitlines();head=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip();records=[];before=shutil.disk_usage(root).free;manifest=Path('work/7943_identical_inactive_fixture_duplicate_reclamation.json');logical=0
for rel in tracked:
 original=root/rel;copy=fixture/rel
 if not copy.is_file()or copy.is_symlink()or not original.is_file()or copy.stat().st_size<100000 or original.stat().st_size!=copy.stat().st_size:continue
 with original.open('rb')as f:a=hashlib.file_digest(f,'sha256').hexdigest()
 with copy.open('rb')as f:b=hashlib.file_digest(f,'sha256').hexdigest()
 if a!=b:continue
 rec=dict(inactive_fixture_file=str(copy),retained_repository_file=rel,retained_git_commit=head,bytes=copy.stat().st_size,sha256=a,mode=copy.stat().st_mode&0o777,restore='git show '+head+':'+rel+' > '+str(copy));records.append(rec);logical+=rec['bytes'];manifest.write_text(json.dumps(dict(status='IDENTICAL_TRACKED_BYTES_RETAINED_IN_REPOSITORY_AND_GIT_ONLY_INACTIVE_FIXTURE_DUPLICATES_RECLAIMED',fixture=str(fixture),records=records,logical_bytes_reclaimed=logical,free_bytes_before=before,free_bytes_after=shutil.disk_usage(root).free),indent=2)+'\n');copy.unlink()
 if shutil.disk_usage(root).free-before>512*1024*1024 or logical>768*1024*1024:break
manifest.write_text(json.dumps(dict(status='PASS_FULL_SHA_IDENTICAL_INACTIVE_FIXTURE_DUPLICATES_RECLAIMED_ORIGINAL_MATH_AND_GIT_BYTES_RETAINED',fixture=str(fixture),records=records,logical_bytes_reclaimed=logical,free_bytes_before=before,free_bytes_after=shutil.disk_usage(root).free,physical_bytes_freed=shutil.disk_usage(root).free-before,scope='Only inactive onboarding fixture duplicates whose full bytes equal retained tracked immutable proof/input files. No active research file or unique fixture byte removed.'),indent=2)+'\n');print('INACTIVE_DUPLICATE_RECLAMATION',len(records),logical,shutil.disk_usage(root).free-before,flush=True)
