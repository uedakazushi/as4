"""Restore exact deleted generated copies from retained SHA-verified inputs."""
from pathlib import Path
import json,hashlib,shutil,os,argparse
p=argparse.ArgumentParser();p.add_argument('--restore',action='store_true');args=p.parse_args();root=Path.cwd();manifest=json.loads((root/'work/4951_exact_duplicate_onboarding_inputs_inventory.json').read_text())
for rec in manifest['files']:
 source=root/rec['retained_source'];target=root/rec['copy'];assert hashlib.file_digest(source.open('rb'),'sha256').hexdigest()==rec['sha256']
 if target.exists():assert hashlib.file_digest(target.open('rb'),'sha256').hexdigest()==rec['sha256'];continue
 if args.restore:target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(source,target);os.chmod(target,rec['mode']);os.utime(target,ns=(rec['atime_ns'],rec['mtime_ns']))
print('RESTORED'if args.restore else'RESTORE_SOURCES_SHA_VERIFIED_USE_--restore',len(manifest['files']))
