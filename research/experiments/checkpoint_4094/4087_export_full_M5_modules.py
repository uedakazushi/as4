from pathlib import Path
import struct,json,time,datetime
ns={};src=Path('work/4074_prepare_M5_plane_quad_witnesses.py').read_text().split('records=[]')[0];exec(compile(src,'fresh_full_M5_univariate_modules','exec'),ns);sources=ns['sources'];targets=ns['targets'];wt=ns['wt'];start=time.monotonic()
def write(path,keys,tids,rows,cols):
 with Path(path).open('wb')as out:
  out.write(struct.pack('<IIII',0x41533548,len(keys),len(tids),len(rows)))
  for k in keys+tids:out.write(struct.pack('<I',k))
  ids={r:i for i,r in enumerate(rows)}
  for r in rows:out.write(struct.pack('<Q',r))
  for col in cols:
   out.write(struct.pack('<I',len(col)))
   for r,cs in col.items():out.write(struct.pack('<II',ids[r],len(cs)));out.write(struct.pack('<'+'q'*len(cs),*cs))
for w in range(3):
 keys=[j for j,col in enumerate(sources)if col and{wt(r)for r in col}=={w}];rows=sorted({r for j in keys for r in sources[j]});tids=[j for j,x in enumerate(ns['target_weights'])if x==w];write('work/4087_weight'+str(w)+'_full_M5.bin',keys,tids,rows,[sources[j]for j in keys]+[targets[j][0]for j in tids]);print('EXPORTED_FULL_M5',w,len(keys),len(rows),len(tids),time.monotonic()-start,flush=True)
write('work/4087_control_module.bin',[0,1,2,3],[0,1,2],list(range(4)),[{0:[1],1:[0,1]},{1:[1,0,1]},{1:[2,0,1]},{2:[0,1]},{0:[1]},{2:[1]},{3:[1]}])
s=Path('.git/logs/refs/remotes/origin/main').read_text().splitlines()[-1].split('\t')[0];sha=s.split()[1];ts=int(s.rsplit(' ',2)[1]);at=datetime.datetime.fromtimestamp(ts,datetime.timezone.utc).isoformat().replace('+00:00','Z');p=Path('research/STATE.json');d=json.loads(p.read_text());d['last_checkpoint']['last_successful_push_at_utc']=at;d['migration_status']['remote_push']='success_main_'+sha[:8]+'_verified_'+at;p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n');print('ACTUAL_PUSH',sha,at)
