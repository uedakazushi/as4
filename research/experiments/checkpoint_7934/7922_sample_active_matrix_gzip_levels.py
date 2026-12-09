from pathlib import Path
import gzip,zlib,json,time,hashlib
p=Path('/tmp/as4-research/7800_S21_original_L_batch31_matrix.bin.gz');results=[];limit=64*1024*1024;start=time.monotonic()
with gzip.open(p,'rb')as f:
 data=f.read(limit)
for level in [1,2,3,6]:
 t=time.monotonic();co=zlib.compressobj(level,zlib.DEFLATED,31);size=0
 for at in range(0,len(data),1024*1024):size+=len(co.compress(data[at:at+1024*1024]))
 size+=len(co.flush());results.append(dict(level=level,compressed_bytes=size,seconds=time.monotonic()-t))
Path('work/7922_active31_matrix_gzip_levels_1_2_3_6_sample.json').write_text(json.dumps(dict(status='DIAGNOSTIC_SAME_MATRIX_RAW_PREFIX_TWO_LOSSLESS_GZIP_LEVELS_NOT_FULL_REPACK_YET',source=str(p),sample_raw_bytes=len(data),sample_raw_sha256=hashlib.sha256(data).hexdigest(),results=results,total_seconds=time.monotonic()-start),indent=2)+'\n');print(results)
