from pathlib import Path
import struct,subprocess,json
from flint import fmpq_poly
x=fmpq_poly([0,1]);sources=[{0:x+1,1:x*x+2},{0:x*x+1,1:x+2}];target={r:(x-1)*sources[0][r]+(x+3)*sources[1][r]for r in [0,1]}
def export(path,cols):
 with Path(path).open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,2,1))
  for j,col in enumerate(cols):
   f.write(struct.pack('<II',j,len(col)))
   for r,p in col.items():
    ts=[(k,int(c))for k,c in enumerate(p.coeffs())if c];f.write(struct.pack('<QI',r,len(ts)))
    for k,c in ts:
     s=str(c).encode();f.write(struct.pack('<II',k,len(s)));f.write(s)
records=[]
for name,tc in [('positive',target),('negative',{**target,2:fmpq_poly([1])})]:
 path='work/4341_'+name+'.bin';export(path,sources+[tc]);p=subprocess.run(['work/4340_univariate_QQ_sparse',path,'work/4341_'+name,'2','--discover'],text=True,capture_output=True,check=True);Path('work/4341_'+name+'.txt').write_text(p.stdout+p.stderr);d=json.load(open('work/4341_'+name+'_report.json'));assert ('ALL_TARGETS_ZERO'in d['status'])==(name=='positive');records.append(d)
p=subprocess.run(['work/4340_univariate_QQ_sparse','work/4341_positive.bin','work/4341_replay','2','work/4341_positive_pivots.txt'],text=True,capture_output=True,check=True);d=json.load(open('work/4341_replay_report.json'));assert 'ALL_TARGETS_ZERO'in d['status'];records.append(d);Path('work/4341_controls.json').write_text(json.dumps({'status':'PASS_POSITIVE_NONMEMBER_EXTRA_ROW_AND_EXACT_REPLAY_CONTROLS','records':records},indent=2)+'\n');print('PASS_POSITIVE_NONMEMBER_EXTRA_ROW_AND_EXACT_REPLAY_CONTROLS')
