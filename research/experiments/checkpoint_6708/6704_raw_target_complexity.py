from pathlib import Path
import hashlib,json,struct,sys,time
started=time.monotonic();records=[]
for name in sys.argv[1:]:
 p=Path(name);d=p.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',d);assert magic==0x4153344B;at=16;targets=[]
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',d,at);at+=8;terms=0;mk=mt=md=0
  for _ in range(nr):
   row,nn=struct.unpack_from('<QI',d,at);at+=12;terms+=nn
   for _ in range(nn):
    e,nc=struct.unpack_from('<II',d,at);at+=8+nc
    if j>=ns:assert e>>16==0;mk=max(mk,e&255);mt=max(mt,e>>8);md=max(md,(e&255)+(e>>8))
  if j>=ns:targets.append({'key':key,'rows':nr,'terms':terms,'max_k_degree':mk,'max_tau_degree':mt,'max_total_parameter_degree':md})
 assert at==len(d);r={'path':name,'source_columns':ns,'target_columns':nt,'targets':targets,'total_target_terms':sum(t['terms']for t in targets),'bytes':len(d),'sha256':hashlib.sha256(d).hexdigest()};records.append(r);print(r,flush=True)
Path('work/6704_comparison_target_complexity.json').write_text(json.dumps({'records':records,'seconds':time.monotonic()-started},indent=2)+'\n')
