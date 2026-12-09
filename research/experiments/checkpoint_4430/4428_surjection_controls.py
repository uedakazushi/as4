from pathlib import Path
import struct,subprocess,json
from flint import fmpq_poly
q=fmpq_poly([0,1]);recs=[]
cases=[('unit',[[q+1]],1,True),('forbidden',[[q+2]],1,False),('missing_source_row',[[q+1]],2,False),('dependent',[[q+1,q+1]],2,False),('coprime_full',[[q+2,q+3],[q+3,q+4]],2,True)]
for name,source,nr,expected in cases:
 path=Path('work/4428_'+name+'.bin')
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,len(source),nr))
  for j,entries in enumerate(source+[[fmpq_poly([int(k==r)])for r in range(nr)]for k in range(nr)]):
   data={r:p for r,p in enumerate(entries)if p};f.write(struct.pack('<II',j,len(data)))
   for r,p in data.items():
    ts=[(e,int(c))for e,c in enumerate(p.coeffs())if c];f.write(struct.pack('<QI',r,len(ts)))
    for e,c in ts:
     ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
 prefix='work/4428_'+name;r=subprocess.run(['work/4427_source_surjection_degree_first',str(path),prefix,'5','--discover'],text=True,capture_output=True,check=True);Path(prefix+'.txt').write_text(r.stdout+r.stderr);rep=json.load(open(prefix+'_report.json'));assert (rep['status']=='ALL_SOURCE_ROWS_SPLIT_BY_EXACT_D_UNIT_PIVOTS')==expected,(name,rep);assert rep['initial_rows']==nr;recs.append({'name':name,'report':rep})
Path('work/4428_surjection_controls.json').write_text(json.dumps({'status':'PASS_D_UNIT_FULL_ROW_SURJECTION_AND_MISSING_ROW_NEGATIVE_CONTROLS','records':recs},indent=2)+'\n');print('PASS_ALL_SURJECTION_CONTROLS',flush=True)
