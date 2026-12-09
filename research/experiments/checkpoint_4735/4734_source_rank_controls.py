from pathlib import Path
import sys,json,struct,subprocess
from flint import fmpz_mpoly_ctx
ctx=fmpz_mpoly_ctx.get(('s','q','u'));s,q,u=ctx.gens();cols=[{10:s*(u-2),11:q*(u-2)},{11:(q+1)*(u-4),12:s*(u-4)}];cols.append({r:cols[0].get(r,ctx.constant(0))+cols[1].get(r,ctx.constant(0)) for r in [10,11,12]})
for kind,expected in [('rank2',2),('rank3_corruption',3)]:
 out='work/4734_control_'+kind
 with Path(out+'.bin').open('wb') as f:
  f.write(struct.pack('<IIII',0x4153344B,0,3,0))
  for j,col in enumerate(cols):
   f.write(struct.pack('<II',j,len(col)))
   for row,poly in col.items():
    if kind=='rank3_corruption' and j==2 and row==11:poly=poly+1
    dd=poly.to_dict();f.write(struct.pack('<QI',row,len(dd)))
    for ex,c in dd.items():text=str(c).encode();packed=int(ex[0])|(int(ex[1])<<8)|(int(ex[2])<<16);f.write(struct.pack('<II',packed,len(text)));f.write(text)
 p=subprocess.run(['work/4734_source_rank_weighted_unit_engine',out+'.bin',out,'10'],capture_output=True,text=True);Path(out+'.txt').write_text(p.stdout+p.stderr);assert p.returncode==0,(kind,p.stdout,p.stderr);r=json.load(open(out+'_report.json'));assert r['status']=='ALL_SOURCE_COLUMNS_ZERO_EXACT_GENERIC_RANK' and r['new_exact_monomial_pivots']==expected and r['nonzero_residual_source_columns']==0
report={'status':'PASS_SOURCE_ONLY_UNIT_ENGINE_ZERO_TARGET_CONTROLS_AND_RANK_CHANGING_CORRUPTION','positive_exact_rank':2,'single_entry_corruption_exact_rank':3,'target_count':0,'nonconstant_row_factors':['u-2','u-4']};Path('work/4734_source_rank_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)
