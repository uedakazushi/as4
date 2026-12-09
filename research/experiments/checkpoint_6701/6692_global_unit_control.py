from pathlib import Path
import json,struct,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
started=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau'));k,tau=ctx.gens();H=(k+5)*tau-6*k+6;Hr=(5*k+1)*tau+6*k-6
path=Path('work/6692_global_unit_control_source.bin')
with path.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,1,2))
 for key,p in [(0,(k+5)*H),(8000,(k+5)*H),(8001,(k+5)*Hr)]:
  f.write(struct.pack('<II',key,2))
  for word,m in [(4,1),(19,2)]:
   q=p*m;f.write(struct.pack('<QI',word,len(q)))
   for e,c in sorted(q.to_dict().items()):
    assert c.denominator==1;bs=str(int(c)).encode();f.write(struct.pack('<II',int(e[0])|(int(e[1])<<8),len(bs)));f.write(bs)
prefix='work/6692_global_unit_control'
with open(prefix+'.txt','w')as log:p=subprocess.run(['work/6691_global_nine_known_AS_unit_prefix',str(path),prefix,'0'],stdout=log,stderr=subprocess.STDOUT)
assert p.returncode==0;report=json.load(open(prefix+'_report.json'));assert report['unit_pivots']==0
raw=Path(prefix+'_residual.bin').read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert(ns,nt)==(1,2);at=16
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',raw,at);at+=8;assert nr==2
 for word,m in [(4,1),(19,2)]:
  w,nn=struct.unpack_from('<QI',raw,at);at+=12;dd={};assert w==word
  for _ in range(nn):
   e,nc=struct.unpack_from('<II',raw,at);at+=8;c=int(raw[at:at+nc]);at+=nc;dd[(e&255,e>>8)]=c
  assert ctx.from_dict(dd)==m*(k+5)
assert at==len(raw)
assert report['target_unit_scales'][0]['factor_powers']==[0]*7+[-1,0]
assert report['target_unit_scales'][1]['factor_powers']==[0]*8+[-1]
out={'status':'PASS_GLOBAL_H_AND_HREF_COMMON_CONTENT_REMOVED_WHILE_UNKNOWN_K_PLUS_FIVE_RETAINED','all_columns_unknown_k_plus_five_retained':True,'known_H_and_Href_removed_with_exact_target_scales':True,'unit_factors':report['unit_factors'],'seconds':time.monotonic()-started,'scope':'Arithmetic unit-set control only; no global original L/B necessity claimed.'}
Path('work/6692_global_unit_control_checked.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
