from pathlib import Path
import struct,subprocess,json
from flint import fmpq_poly
q=fmpq_poly([0,1]);records=[]
for name,target,extra,expected in [('same_factor',q+2,False,True),('multiple_factor',(q+2)**2,False,True),('forbidden_unit',fmpq_poly([1]),False,False),('new_row',q+2,True,False)]:
 p=Path('work/4384_'+name+'.bin')
 with p.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,1,1))
  for j,col in [(0,{0:q+2}),(1,{0:target,**({1:fmpq_poly([1])}if extra else{})})]:
   f.write(struct.pack('<II',j,len(col)))
   for r,poly in col.items():
    ts=[(k,int(c))for k,c in enumerate(poly.coeffs())if c];f.write(struct.pack('<QI',r,len(ts)))
    for k,c in ts:
     ss=str(c).encode();f.write(struct.pack('<II',k,len(ss)));f.write(ss)
 prefix='work/4384_'+name;x=subprocess.run(['work/4383_localized_D_admissible',str(p),prefix,'5','--discover'],text=True,capture_output=True,check=True);Path(prefix+'.txt').write_text(x.stdout+x.stderr);d=json.load(open(prefix+'_report.json'));assert ('ALL_TARGETS_ZERO'in d['status'])==expected,(name,d);records.append({'name':name,'report':d})
Path('work/4384_exact_quotient_controls.json').write_text(json.dumps({'status':'PASS_NONUNIT_PIVOT_EXACT_QUOTIENT_AND_FORBIDDEN_DIVISION_CONTROLS','records':records},indent=2)+'\n');print('PASS_NONUNIT_PIVOT_EXACT_QUOTIENT_AND_FORBIDDEN_DIVISION_CONTROLS',flush=True)
