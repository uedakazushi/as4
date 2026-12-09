from pathlib import Path
from flint import fmpz_mpoly_ctx
import struct,json,subprocess
ctx=fmpz_mpoly_ctx.get(('s','q','u'));s,q,u=ctx.gens();A={10:s+1,11:q};B={10:s+1000000008,11:q};cols=[A,B,{r:-p for r,p in A.items()},A];path='work/4736_signed_duplicate_control.bin'
with Path(path).open('wb') as f:
 f.write(struct.pack('<IIII',0x4153344B,0,4,0))
 for j,col in enumerate(cols):
  f.write(struct.pack('<II',j,len(col)))
  for row,p in col.items():
   dd=p.to_dict();f.write(struct.pack('<QI',row,len(dd)))
   for ex,c in dd.items():b=str(c).encode();packed=int(ex[0])|(int(ex[1])<<8)|(int(ex[2])<<16);f.write(struct.pack('<II',packed,len(b)));f.write(b)
p=subprocess.run(['work/4736_signed_duplicate_column_diagnostic',path,'work/4736_signed_duplicate_control','30'],capture_output=True,text=True);Path('work/4736_signed_duplicate_control.txt').write_text(p.stdout+p.stderr);assert p.returncode==0,(p.stdout,p.stderr);r=json.load(open('work/4736_signed_duplicate_control_report.json'));assert r['distinct_columns']==2 and r['exact_signed_duplicate_columns']==2 and r['duplicates']==[[2,0,-1],[3,0,1]] and r['rejected_modular_hash_matches']>=1;report={'status':'PASS_POSITIVE_NEGATIVE_SIGN_DUPLICATES_AND_INTENTIONAL_MODULAR_HASH_COLLISION_REJECTION','distinct':2,'duplicates':2,'coefficient_changed_by_hash_prime_rejected':True};Path('work/4736_signed_duplicate_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'])
