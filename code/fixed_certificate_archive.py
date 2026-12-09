"""Hash-checked fixed JSON/gzip certificates, with bounded Git-sized chunks."""
import gzip,hashlib,json
from pathlib import Path

def read_archive(path):
    path=Path(path)
    if path.is_file():raw=path.read_bytes()
    else:
        manifest=path.with_name(path.name+'.parts.json');r=json.loads(manifest.read_text())
        assert r['status']=='HASHED_SPLIT_GZIP_FIXED_CERTIFICATE'and r['logical_filename']==path.name
        pieces=[]
        for record in r['chunks']:
            assert Path(record['filename']).name==record['filename']
            data=(path.parent/record['filename']).read_bytes()
            assert len(data)==record['bytes']and hashlib.sha256(data).hexdigest()==record['sha256'],'certificate chunk mismatch'
            pieces.append(data)
        raw=b''.join(pieces)
        assert len(raw)==r['gzip_bytes']and hashlib.sha256(raw).hexdigest()==r['gzip_sha256'],'whole certificate mismatch'
    unpacked=gzip.decompress(raw)if path.suffix=='.gz'else raw
    if not path.is_file():assert hashlib.sha256(unpacked).hexdigest()==r['uncompressed_sha256']
    return json.loads(unpacked)

def write_new_archive(path,value,chunk_bytes=40*1024*1024,single_bytes=90*1024*1024):
    """Write NEW evidence only; never replace an existing golden certificate."""
    path=Path(path);manifest=path.with_name(path.name+'.parts.json')
    assert not path.exists()and not manifest.exists(),'fixed certificate already exists'
    unpacked=(json.dumps(value,indent=2)+'\n').encode();raw=gzip.compress(unpacked,mtime=0)
    if len(raw)<=single_bytes:path.write_bytes(raw);return [str(path)]
    chunks=[];written=[]
    for i,start in enumerate(range(0,len(raw),chunk_bytes)):
        data=raw[start:start+chunk_bytes];part=path.with_name(path.name+f'.part{i:03d}')
        assert not part.exists(),'fixed certificate chunk already exists';part.write_bytes(data);written.append(str(part))
        chunks.append({'filename':part.name,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()})
    r={'status':'HASHED_SPLIT_GZIP_FIXED_CERTIFICATE','logical_filename':path.name,
       'gzip_bytes':len(raw),'gzip_sha256':hashlib.sha256(raw).hexdigest(),
       'uncompressed_sha256':hashlib.sha256(unpacked).hexdigest(),'chunks':chunks}
    manifest.write_text(json.dumps(r,indent=2)+'\n');written.append(str(manifest));assert read_archive(path)==value
    return written
