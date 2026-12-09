from pathlib import Path
import struct,json,time
st=time.monotonic();prof=json.loads(Path('work/3825_axis_selected_profile.json').read_text());raw=memoryview(Path('work/3842_axis_V4_QQ_prefix.json.state').read_bytes());pos=0

def get(fmt):
 global pos
 v=struct.unpack_from(fmt,raw,pos);pos+=struct.calcsize(fmt);return v
magic,ns,nt=get('<III');assert magic==0x41533453 and nt==3;p=998244353;targets={}
for _ in range(ns+nt):
 key,count=get('<II');want=key>=5940;dd={}
 for _ in range(count):
  row,n=get('<QI');co={}
  for _ in range(n):
   e,k=get('<II')
   if want:
    q=raw[pos:pos+k].tobytes().decode().split('/');a=int(q[0]);b=int(q[1])if len(q)==2 else 1;c=a*pow(b,-1,p)%p
    if c:co[e]=c
   pos+=k
  if want and co:dd[row]=co
 if want:targets[key]=dd
assert pos==len(raw);del raw
for full in[False,True]:
 rows=prof['all_row_keys'][:]if full else prof['core_row_keys'][:]
 if full:
  for r in sorted(set(r for d in targets.values()for r in d)-set(rows)):rows.append(r)
 lookup={r:j for j,r in enumerate(rows)};old=Path('work/3825_axis_selected_'+('full'if full else'core')+'.coo').read_text().splitlines();oldheader=list(map(int,old[0].split()));source_lines=[line for line in old[1:]if int(line.split(' ',1)[0])<1376];target_lines=[]
 for j in range(3):
  for r,co in targets[5940+j].items():
   if r not in lookup:continue
   deg=max(co);target_lines.append(f'{1376+j} {lookup[r]} {deg+1} '+' '.join(str(co.get(e,0))for e in range(deg+1)))
 out=Path('work/3843_axis_V4_selected_'+('full'if full else'core')+'.coo');out.write_text(f'{p} 1379 {len(rows)} {len(source_lines)+len(target_lines)}\n'+'\n'.join(source_lines+target_lines)+'\n');print('V4_SELECTED_PML_INPUT',full,len(rows),len(target_lines),time.monotonic()-st,flush=True)
