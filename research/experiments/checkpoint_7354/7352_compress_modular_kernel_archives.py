from pathlib import Path
import gzip,hashlib,json
paths=['work/7344_degree2_raw.json','work/7350_degree2_raw_p1000000009.json','work/7350_degree2_raw_p998244353.json'];records=[]
for i,p in enumerate(paths):
 source=Path(p);target=Path(f'work/7352_modular_kernel_{i}.json.gz');rawsha=hashlib.file_digest(source.open('rb'),'sha256').hexdigest()
 with source.open('rb')as f,gzip.GzipFile(str(target),'wb',mtime=0)as out:
  while b:=f.read(1<<20):out.write(b)
 assert hashlib.file_digest(gzip.open(target,'rb'),'sha256').hexdigest()==rawsha;records.append(dict(original=p,canonical_compressed=str(target),raw_sha256=rawsha,raw_bytes=source.stat().st_size,compressed_sha256=hashlib.file_digest(target.open('rb'),'sha256').hexdigest(),compressed_bytes=target.stat().st_size,restore='gzip decompress canonical_compressed to original; bytes verified'))
Path('work/7352_modular_kernel_archive_binding.json').write_text(json.dumps(dict(status='PASS_THREE_COMPLETE_MODULAR_KERNEL_JSON_ARCHIVES_DECOMPRESSED_SHA_IDENTICAL',records=records),indent=2)+'\n');print([(x['raw_bytes'],x['compressed_bytes'])for x in records])
