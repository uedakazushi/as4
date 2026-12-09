import json,re,gzip
from pathlib import Path
out={'generic':[],'constants':[]}
for name,count in [('x1_e0',14),('x1_e1',30),('x1_one',8),('x1_two',10),('x0_delta_w0',6),('x0_delta_w1',6),('x0_zero_one',11),('x0_zero_two',10)]:
 generic=name in['x1_e0','x1_e1'];stem=name+('_minimal'if generic else'');rec=json.loads(Path('work/312_'+stem+'_pf.json').read_text());rec['name']=name;rec['target_count']=count;rec['powers']=[list(map(int,m))for m in re.findall(r'^POWER (\d+)\|(\d+)\|(\d+)$',Path('work/312_'+stem+'_lift.log').read_text(),re.M)]
 if name=='x0_zero_two':
  G={};A=[];V=[]
  for line in Path('work/312_x0_zero_two_factored.txt').read_text().splitlines():
   parts=line.split('|')
   if parts[0]=='G':G[int(parts[1])-1]=parts[2]
   elif parts[0]=='A':A.append([int(parts[1])-1,int(parts[2])-1,parts[3]])
   else:V.append([int(parts[1])-1,int(parts[2])-1,parts[3]])
  rec['factored']={'G':G,'A':A,'V':V}
 else:
  W=[]
  for line in Path('work/312_'+stem+'_witness.txt').read_text().splitlines():
   i,j,v=line.split('|')
   if v!='0':W.append([int(i)-1,int(j)-1,v])
  rec['witness']=W
 out['generic'if generic else'constants'].append(rec)
out['zero_constant']=json.loads(Path('work/311_x1_zero.json').read_text());raw=json.dumps(out,indent=2).encode();dest=Path('research_inputs/scalar_quarter_three_point_transverse_coordinate_flag_excluded_witness.json.gz');dest.write_bytes(gzip.compress(raw,mtime=0));print('PACKED',len(raw),dest.stat().st_size,flush=True)
for rec in out['generic']+out['constants']:print(rec['name'],len(rec['N']),len(rec['pfaffians']),rec['target_count'],flush=True)
