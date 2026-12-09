"""Local exact-tree bridge for the authorized GitHub App FF checkpoint.

No credentials or Git configuration are changed. Never changes the remote ref.
The companion JS uses the connected App, expected old head, and force=false.
"""
from pathlib import Path
import subprocess as sp, json, hashlib, sys, os, base64, datetime
PREFIX=Path('work/8370_transfer')
MANIFEST=Path(str(PREFIX)+'_manifest.json')
def git(*args, data=None):
 return sp.check_output(['git',*args],input=data)
def gs(*args):return git(*args).decode().strip()
def write(p,obj):Path(p).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n')
def get():return json.load(open(MANIFEST))
mode=sys.argv[1]
if mode=='prepare':
 assert gs('branch','--show-current')=='main'
 assert gs('remote','get-url','origin') in ['https://github.com/uedakazushi/as4.git','git@github.com:uedakazushi/as4.git']
 assert not gs('status','--porcelain'), 'Commit the concrete checkpoint first'
 base=gs('rev-parse','refs/remotes/origin/main');head=gs('rev-parse','HEAD')
 assert base!=head;sp.run(['git','merge-base','--is-ancestor',base,head],check=True)
 elements=[]
 parts=git('diff-tree','-r','--raw','-z',base,head).split(b'\0');i=0
 while i<len(parts) and parts[i]:
  meta=parts[i].decode().split();path=parts[i+1].decode();i+=2
  oldmode,newmode,oldsha,newsha,status=meta;oldmode=oldmode.lstrip(':')
  assert status in ['A','M','D'],status
  assert newmode in ['000000','100644','100755'],newmode
  elements.append(dict(path=path,mode=newmode if status!='D' else oldmode,type='blob',sha=newsha if status!='D' else None))
 blobs=[];folder=Path(str(PREFIX)+'_blobs');folder.mkdir(exist_ok=True)
 for sha in sorted({a['sha']for a in elements if a['sha'] is not None}):
  assert gs('cat-file','-t',sha)=='blob'
  data=git('cat-file','blob',sha)
  assert len(data)<=8*1024**2, 'Chunk artifact into <=8MiB blobs before preparing App transfer'
  assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==sha
  (folder/(sha+'.bin')).write_bytes(data);blobs.append(dict(sha=sha,size=len(data)))
 blobs.sort(key=lambda a:a['size'])
 m=dict(base=base,head=head,tree=gs('rev-parse','HEAD^{tree}'),base_tree=gs('rev-parse',base+'^{tree}'),tree_elements=elements,new_blobs=blobs,total_new_blob_bytes=sum(b['size']for b in blobs),message=git('show','-s','--format=%B','HEAD').decode().rstrip('\n'))
 write(MANIFEST,m);print(json.dumps({k:v for k,v in m.items()if k not in ['tree_elements','new_blobs','message']}),len(blobs),'new blobs')
elif mode=='chunk':
 m=get();a=m['new_blobs'][int(sys.argv[2])]
 with (Path(str(PREFIX)+'_blobs')/(a['sha']+'.bin')).open('rb')as f:data=os.pread(f.fileno(),int(sys.argv[4]),int(sys.argv[3]))
 print(base64.b64encode(data).decode())
elif mode=='reconstruct':
 m=get();j=json.load(open(str(PREFIX)+'_remote_commit.json'));sha=j['sha']
 assert j['tree']['sha']==m['tree'] and [p['sha']for p in j['parents']]==[m['base']]
 def identity(x,zone):
  seconds=int(datetime.datetime.fromisoformat(x['date'].replace('Z','+00:00')).timestamp())
  return x['name']+' <'+x['email']+'> '+str(seconds)+' '+zone
 zones=['+0900','+0000']+[('+'if n>=0 else '-')+f'{abs(n)//60:02d}{abs(n)%60:02d}'for n in range(-840,841,15)]
 found=None
 for az in dict.fromkeys(zones):
  for cz in dict.fromkeys(zones):
   for end in ['', '\n','\n\n']:
    raw=('tree '+m['tree']+'\nparent '+m['base']+'\nauthor '+identity(j['author'],az)+'\ncommitter '+identity(j['committer'],cz)+'\n\n'+j['message']+end).encode()
    if hashlib.sha1(b'commit '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==sha:found=raw;break
   if found:break
  if found:break
 assert found is not None,'Exact remote commit reconstruction failed; no local refs touched'
 assert git('hash-object','-t','commit','-w','--stdin',data=found).decode().strip()==sha
 assert gs('rev-parse','HEAD')==m['head'] and not gs('status','--porcelain')
 assert gs('rev-parse',sha+'^{tree}')==gs('write-tree')==m['tree']
 bundle=str(PREFIX)+'_original_local.bundle'
 sp.run(['git','bundle','create',bundle,'HEAD','^'+m['base']],check=True)
 sp.run(['git','bundle','verify',bundle],check=True,capture_output=True)
 write(str(PREFIX)+'_reconstruction.json',dict(status='PASS_EXACT_GIT_COMMIT_OBJECT_SHA_IDENTICAL_TREE_AND_BUNDLED_ORIGINAL',remote_commit=sha,tree=m['tree'],original_local=m['head'],bundle=bundle,bundle_sha256=hashlib.sha256(Path(bundle).read_bytes()).hexdigest()))
 print('EXACT_REMOTE_COMMIT_LOCAL_RECONSTRUCTION_PASS',sha)
elif mode=='align':
 m=get();j=json.load(open(str(PREFIX)+'_remote_commit.json'));sha=j['sha'];ref=json.load(open(str(PREFIX)+'_verified_remote_ref.json'))
 assert ref['object']['sha']==sha and gs('rev-parse','HEAD')==m['head'] and not gs('status','--porcelain')
 assert gs('rev-parse',sha+'^{tree}')==gs('write-tree')==m['tree']
 sp.run(['git','merge-base','--is-ancestor',m['base'],sha],check=True)
 sp.run(['git','update-ref','-m','Align verified App FF; identical tree, original bundled','refs/heads/main',sha,m['head']],check=True)
 sp.run(['git','update-ref','refs/remotes/origin/main',sha,m['base']],check=True)
 now=datetime.datetime.now(datetime.timezone.utc).isoformat()
 receipt=dict(status='PASS_CONNECTED_GITHUB_APP_EXPECTED_HEAD_FORCE_FALSE_MAIN_IDENTICAL_LOCAL_TREE',old_remote=m['base'],remote_commit=sha,original_unpublished_local_commit=m['head'],identical_tree=m['tree'],verified_at_utc=now,force=False,auth_settings_changed=False,original_bundle=str(PREFIX)+'_original_local.bundle')
 write(str(PREFIX)+'_remote_save_receipt.json',receipt)
 p=Path('research/STATE.json');s=json.load(open(p));s['last_checkpoint'].update(last_successful_push_at_utc=now,last_successful_remote_checkpoint_at_utc=now,verified_remote_sha=sha,last_verified_remote_sha=sha,last_verified_remote_at_utc=now,remote_push_pending=False,save_status='verified_GitHub_App_force_false_expected_head_fast_forward',save_transport='GitHub App Git objects and expected-head force-false main update',remote_save_receipt=str(PREFIX)+'_remote_save_receipt.json');write(p,s)
 print('VERIFIED_REMOTE_SAVE_AND_IDENTICAL_LOCAL_HEAD_ALIGNMENT_PASS',sha,now)
else:raise ValueError(mode)
