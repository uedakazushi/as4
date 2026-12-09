from pathlib import Path
import hashlib,json
M=json.load(open('work/7702_fixed_C0_unprojected144_exact_QQ_alternative_manifest.json'));source=Path(M['whole_matrix_path']);dest=Path('research/experiments/checkpoint_7705');dest.mkdir(exist_ok=True);parts=[];h=hashlib.sha256();total=0
with open(source,'rb')as f:
 i=0
 while True:
  data=f.read(18000000)
  if not data:break
  name=f'7705_exact_QQ_C0_144_matrix_part_{i:03}.gzpart';path=dest/name;path.write_bytes(data);sha=hashlib.sha256(path.read_bytes()).hexdigest();assert sha==hashlib.sha256(data).hexdigest();parts.append({'file':name,'bytes':len(data),'sha256':sha});h.update(data);total+=len(data);i+=1
assert h.hexdigest()==M['whole_matrix_gzip_sha256']and total==M['whole_matrix_gzip_bytes'];r=dict(status='PASS_CANONICAL_EXACT_QQ_C0_144_MATRIX_LITERAL_GZIP_CHUNKS_BYTE_REASSEMBLY',parts=parts,whole_gzip_sha256=h.hexdigest(),whole_gzip_bytes=total,whole_raw_sha256=M['whole_matrix_raw_sha256'],whole_raw_bytes=M['whole_matrix_raw_bytes'],source_manifest='work/7702_fixed_C0_unprojected144_exact_QQ_alternative_manifest.json',reassembly='Concatenate the listed .gzpart files in this exact order into one .bin.gz. Check the whole gzip SHA256 and byte count; decompression gives the pinned AS4U version5 exact QQ matrix. Parts are literal byte fragments, not individual gzip streams.');Path('work/7705_canonical_QQ144_matrix_chunk_manifest.json').write_text(json.dumps(r,indent=2)+'\n');(dest/'7705_canonical_QQ144_matrix_chunk_manifest.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],total,flush=True)
