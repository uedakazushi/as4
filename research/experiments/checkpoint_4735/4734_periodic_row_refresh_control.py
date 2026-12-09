from pathlib import Path
from flint import fmpz_mpoly_ctx
import struct,json,subprocess
ctx=fmpz_mpoly_ctx.get(('s','q','u'));s,q,u=ctx.gens();base=[{10+j:(u-2)*(s+j+1)} for j in range(6)];extra={10+j:(u-2)*(s+j+1) for j in range(6)}
for kind,expected in [('rank6',6),('rank7',7)]:
 cols=base+[dict(extra)]
 if kind=='rank7':cols[-1][20]=ctx.constant(1)
 path='work/4734_periodic_'+kind+'.bin';prefix='work/4734_periodic_'+kind
 with Path(path).open('wb') as f:
  f.write(struct.pack('<IIII',0x41533458,0,7,0))
  for j,col in enumerate(cols):
   f.write(struct.pack('<II',j,len(col)))
   for row,pol in col.items():
    d=pol.to_dict();f.write(struct.pack('<QI',row,len(d)))
    for ex,c in d.items():b=str(c).encode();f.write(struct.pack('<IIII',*map(int,ex),len(b)));f.write(b)
 p=subprocess.run(['work/4734_source_rank_weighted_unit_engine',path,prefix,'20'],capture_output=True,text=True);assert p.returncode==0,(p.stdout,p.stderr);r=json.load(open(prefix+'_report.json'));assert r['status']=='ALL_SOURCE_COLUMNS_ZERO_EXACT_GENERIC_RANK' and r['new_exact_monomial_pivots']==expected;assert 'PERIODIC_EXACT_ROW_CONTENT_REFRESH 5' in p.stdout;Path(prefix+'.txt').write_text(p.stdout)
r={'status':'PASS_WEIGHTED_UNIT_PIVOTS_AND_PERIODIC_ROW_REFRESH_AFTER_NULL_COLUMN_REMOVALS','exact_ranks':[6,7],'periodic_refresh_executed_at_pivot':5};Path('work/4734_periodic_row_refresh_control.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
