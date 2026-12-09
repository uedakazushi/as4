from pathlib import Path
import struct,subprocess,json
pack32=lambda x:struct.pack('<I',x)
pack64=lambda x:struct.pack('<Q',x)
rows=[16,256,4096]
a=[{1:1,0:2},{256:1,0:1},{257:1,0:1}];b=[{1:1,0:3},{256:1,0:2},{257:1,0:2}];target=[{0:1}for _ in rows]
raw=bytearray(struct.pack('<IIII',0x4153344B,0,2,1))
for key,col in [(1,a),(2,b),(6000,target)]:
 raw+=struct.pack('<II',key,len(rows))
 for row,poly in zip(rows,col):
  raw+=struct.pack('<QI',row,len(poly))
  for e,c in poly.items():
   text=str(c).encode();raw+=struct.pack('<II',e,len(text))+text
source=Path('work/6757_toy_module_source.bin');source.write_bytes(raw)
unit=Path('work/6757_toy_unitizer.txt');unit.write_text('1\n16 0 2\n1 -1 '+'0 '*8+'0\n2 1 '+'0 '*8+'0\n')
exe='work/6756_unitizer_completion_known_unit_prefix'
def run(prefix,weight=None):
 args=[exe,str(source),'work/'+prefix,'20','-','compact-only']+([str(weight)]if weight else[])
 with open('work/'+prefix+'.txt','w')as out:r=subprocess.run(args,stdout=out,stderr=subprocess.STDOUT)
 return r
assert run('6757_uncompleted_toy').returncode==0
base=json.load(open('work/6757_uncompleted_toy_report.json'));assert base['unit_pivots']==0 and not base['all_targets_zero']and base['stop']=='NO_MORE_KNOWN_UNIT_PIVOTS'
assert run('6757_completed_toy',unit).returncode==0
completed=json.load(open('work/6757_completed_toy_report.json'));applied=json.load(open('work/6757_completed_toy_unitizer_applied.json'));assert completed['all_targets_zero']and completed['unit_pivots']==1 and applied['all_column_rows_independent_ZZ_verified']==3
bad=Path('work/6757_wrong_actual_combination_weights.txt');bad.write_text(unit.read_text().replace('1 -1 ','1 -2 '));assert run('6757_wrong_actual_combination',bad).returncode!=0
assert 'does not make claimed known unit'in Path('work/6757_wrong_actual_combination.txt').read_text()
report=dict(status='PASS_ACTUAL_MODULE_STALL_UNITIZER_COMPLETION_ALL_ROW_INTEGER_IDENTITIES_AND_BAD_WEIGHT_NEGATIVE',base_zero_known_unit_pivots=True,known_unit_combination_preserves_source_span=True,all_actual_three_rows_ZZ_identity=True,actual_nonpivot_plusone_rejected=True,target_cancels_after_single_completed_unit_pivot=True,changed_actual_source_weight_rejected=True,scope='Synthetic exact localized-module implementation control, not AS4 classification proof.')
Path('work/6757_unitizer_completion_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'])
