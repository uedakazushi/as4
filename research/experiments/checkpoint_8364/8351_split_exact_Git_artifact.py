from pathlib import Path
import hashlib,gzip,json,shutil
p=Path('research/experiments/checkpoint_8349/8340_quadratic_row_division_independent_certificate.json.gz');raw=p.read_bytes();sha=hashlib.sha256(raw).hexdigest();reference=json.load(open('work/8340_complete_source_division_coefficient_archive.json'));assert sha==reference['gzip_sha256']
folder=Path(str(p)+'.parts');folder.mkdir(exist_ok=False);parts=[]
for i,a in enumerate(range(0,len(raw),8*1024**2)):
 data=raw[a:a+8*1024**2];q=folder/(f'{i:03d}.bin');q.write_bytes(data);parts.append(dict(name=q.name,bytes=len(data),sha256=hashlib.sha256(data).hexdigest()))
joined=b''.join((folder/a['name']).read_bytes()for a in parts);assert joined==raw;decoded=gzip.decompress(joined);assert len(decoded)==reference['original_bytes']and hashlib.sha256(decoded).hexdigest()==reference['original_sha256']
manifest=dict(status='PASS_EXACT_CHUNK_CONCATENATION_AND_FULL_GZIP_RAW_RESTORATION',original_filename=p.name,compressed_bytes=len(raw),compressed_sha256=sha,decoded_RAW_bytes=len(decoded),decoded_RAW_sha256=hashlib.sha256(decoded).hexdigest(),max_chunk_bytes=8*1024**2,parts=parts,reason='GitHub App MCP request body maximum16MiB including base64; each binary blob is at most8MiB',restore_python="from pathlib import Path; import json,hashlib; d=Path("+repr(str(folder))+"); m=json.loads((d/'manifest.json').read_text()); b=b''.join((d/p['name']).read_bytes()for p in m['parts']); assert len(b)==m['compressed_bytes']and hashlib.sha256(b).hexdigest()==m['compressed_sha256']; (d.parent/m['original_filename']).write_bytes(b)")
(folder/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');p.unlink();Path('work/8351_chunked_artifact_certificate.json').write_text(json.dumps(manifest,indent=2)+'\n');print('EXACT_GIT_ARTIFACT_SPLIT_AND_FULL_RAW_VERIFY_PASS',len(raw),len(decoded))
# Preserve failed transfer state and all original local commits; only final-tree blobs are needed remotely.
shutil.copy2('work/8350_transfer_manifest.json','work/8350_transfer_manifest_before_chunking.json')
for name in ['README.md','research/HANDOFF.md','research/TASKS.md','research/experiments/checkpoint_8349/README.txt']:
 q=Path(name);q.write_text('保存追記: GitHub Appの16MiB request body上限により14MB圧縮証明書を8MiB以下の二片へ分割した。checkpoint_8349内の.json.gz.parts/manifest.jsonで全圧縮/元RAWハッシュと復元命令を確認できる。数学内容は全バイト一致、main保存は8353 helperで再試行。\n\n'+q.read_text())
q=Path('research/STATE.json');j=json.load(open(q));j['last_checkpoint'].update(save_status='App_retry_exact_chunked_artifact_after_16MiB_RPC_body_rejection',artifact_transport_certificate='work/8351_chunked_artifact_certificate.json');q.write_text(json.dumps(j,ensure_ascii=False,indent=2)+'\n')
