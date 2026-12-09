from pathlib import Path
import struct,json,subprocess

def write(name,source,extra=False):
 path=Path('work/4371_'+name+'.bin')
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,1,1))
  for key,col in [(0,{0:source}),(1,{0:{0:1},**({1:{0:1}}if extra else{})})]:
   f.write(struct.pack('<II',key,len(col)))
   for row,ts in col.items():
    f.write(struct.pack('<QI',row,len(ts)))
    for e,c in ts.items():
     s=str(c).encode();f.write(struct.pack('<II',e,len(s)));f.write(s)
 return path
out=[]
for name,src,extra,expected in [('allowed_q_plus1',{0:1,1:1},False,True),('forbidden_q_plus2',{0:2,1:1},False,False),('new_row_negative',{0:1,1:1},True,False)]:
 p=write(name,src,extra);prefix='work/4371_'+name;r=subprocess.run(['work/4370_localized_D_solver',str(p),prefix,'3','--discover'],text=True,capture_output=True,check=True);Path(prefix+'.txt').write_text(r.stdout+r.stderr);d=json.load(open(prefix+'_report.json'));assert ('ALL_TARGETS_ZERO'in d['status'])==expected;out.append({'name':name,'report':d})
Path('work/4371_localization_controls.json').write_text(json.dumps({'status':'PASS_ALLOWED_DIVISOR_FORBIDDEN_DIVISOR_AND_NEW_ROW_CONTROLS','records':out},indent=2)+'\n');print('PASS_ALLOWED_DIVISOR_FORBIDDEN_DIVISOR_AND_NEW_ROW_CONTROLS',flush=True)
