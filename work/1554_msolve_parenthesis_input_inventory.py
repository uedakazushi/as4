from pathlib import Path
import json,re
records=[]
for root in('work','research/experiments'):
 for p in Path(root).rglob('*.in'):
  if not p.is_file()or p.stat().st_size>5_000_000:continue
  try:text=p.read_text()
  except(UnicodeError,OSError):continue
  lines=text.splitlines()
  if len(lines)<3 or not re.fullmatch(r'\d+',lines[1].strip()):continue
  polytext='\n'.join(lines[2:])
  if'('not in polytext:continue
  records.append({'path':str(p),'characteristic':lines[1].strip(),'parenthesis_count':polytext.count('('),'scope':'Quarantineanyinferencebasedsolelyonmsolveparsingthisunexpandedinput;QQidentitiesandindependentSingularreplaysunaffected'})
Path('work/1554_msolve_parenthesis_input_quarantine.json').write_text(json.dumps({'evidence':'1552positivecontrols:x*(x+1)-2incorrectlygivesx-2;z*(x+1)-1,x-1incorrectlygivesz-1ratherthan2z-1','affected_inputs':records},indent=2)+'\n');print('PARENTHESIS_AFFECTED_INPUTS',len(records));print('\n'.join(q['path']for q in records))
