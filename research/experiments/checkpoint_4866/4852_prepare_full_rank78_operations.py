from pathlib import Path
import json,gzip,hashlib,time
st=time.monotonic();prefix=Path('work/4831_tzero_exact_prefix67_operations.txt').read_bytes();suffix=Path('work/4849_exact_suffix67_to78_operations.txt').read_bytes();assert sum(line.startswith(b'PIVOT\t')for line in prefix.splitlines())==67;assert sum(line.startswith(b'PIVOT\t')for line in suffix.splitlines())==11
all_operations=prefix+suffix;out=Path('work/4852_full_tzero_rank78_operations.txt.gz')
with out.open('wb')as target:
 with gzip.GzipFile(fileobj=target,mode='wb',compresslevel=6,mtime=0)as stream:stream.write(all_operations)
assert gzip.decompress(out.read_bytes())==all_operations
report={'status':'PREPARED_FULL78_EXACT_OPERATION_LITERAL_INDEPENDENT_SUFFIX_REPLAY_SEPARATE_PENDING','full_decompressed_sha256':hashlib.sha256(all_operations).hexdigest(),'full_decompressed_bytes':len(all_operations),'gzip_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'gzip_bytes':out.stat().st_size,'prefix67_sha256':hashlib.sha256(prefix).hexdigest(),'suffix11_sha256':hashlib.sha256(suffix).hexdigest(),'total_pivots':78,'seconds':time.monotonic()-st};Path('work/4852_full_rank78_operations_manifest.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['gzip_bytes'],report['seconds'],flush=True)
