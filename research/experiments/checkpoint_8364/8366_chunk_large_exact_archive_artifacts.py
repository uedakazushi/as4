from pathlib import Path
import json,hashlib,gzip

def chunk_archive(root):
 records=[]
 for p in list(Path(root).rglob('*')):
  if not p.is_file()or p.stat().st_size<=8*1024**2:continue
  raw=p.read_bytes();folder=Path(str(p)+'.parts');assert not folder.exists();folder.mkdir();parts=[]
  for i,start in enumerate(range(0,len(raw),8*1024**2)):
   data=raw[start:start+8*1024**2];part=folder/(f'{i:03d}.bin');part.write_bytes(data);parts.append(dict(name=part.name,bytes=len(data),sha256=hashlib.sha256(data).hexdigest()))
  joined=b''.join((folder/a['name']).read_bytes()for a in parts);assert joined==raw
  record=dict(status='PASS_EXACT_CHUNK_RESTORATION',original_filename=p.name,compressed_or_original_bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),max_chunk_bytes=8*1024**2,parts=parts,restore_python="from pathlib import Path; import json,hashlib; d=Path("+repr(str(folder))+"); m=json.loads((d/'manifest.json').read_text()); b=b''.join((d/p['name']).read_bytes()for p in m['parts']); assert len(b)==m['compressed_or_original_bytes']and hashlib.sha256(b).hexdigest()==m['sha256']; (d.parent/m['original_filename']).write_bytes(b)")
  if p.suffix=='.gz':
   decoded=gzip.decompress(joined);record.update(decoded_RAW_bytes=len(decoded),decoded_RAW_sha256=hashlib.sha256(decoded).hexdigest())
  (folder/'manifest.json').write_text(json.dumps(record,indent=2)+'\n');p.unlink();records.append(dict(path=str(folder),**record))
 return records
if __name__=='__main__':
 import sys
 print(json.dumps(chunk_archive(sys.argv[1]),indent=2))
