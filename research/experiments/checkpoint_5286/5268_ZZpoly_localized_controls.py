from pathlib import Path
import struct,subprocess,json
# Isolating the coefficients inverted by the work solver.
results=[]
for name,co,expected in [('unit_const',{0:2},True),('unit_q',{1:1},True),('unit_half',{1:2,0:-1},True),('unit_pm1',{2:1,0:-1},True),('nonunit_two',{1:1,0:-2},False),('nonunit_negative_half',{1:2,0:1},False)]:
 p=Path('work/5268_'+name+'.bin')
 with p.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,1,1))
  for j,dd in enumerate([co,{0:1}]):
   f.write(struct.pack('<IIQI',j,1,0,len(dd)))
   for e,c in dd.items():
    text=str(c).encode();f.write(struct.pack('<II',e,len(text)));f.write(text)
 r=subprocess.run(['work/5267_ZZpoly_localized_univariate',str(p),'work/5268_'+name,'3','--discover'],capture_output=True,text=True,check=True);d=json.load(open('work/5268_'+name+'_report.json'));assert ('ALL_TARGETS_ZERO'in d['status'])==expected;results.append({'name':name,'expected_membership':expected,**d})
Path('work/5268_controls.json').write_text(json.dumps(results,indent=2)+'\n');print('PASS_LOCALIZED_D_POSITIVE_AND_EXCLUDED_FACTOR_CONTROLS',flush=True)
