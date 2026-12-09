from pathlib import Path
import struct,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('s',));W=ctx.gens()[:9];oldctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));pc=fmpq_mpoly_ctx.get(('k','tau'));zero=ctx.constant(0)
def specialize(text):
 d={}
 for e,c in fmpq_mpoly(text,oldctx).to_dict().items():x=tuple(e[:9])+(int(e[10]),);d[x]=d.get(x,0)+c*3**int(e[9])
 return ctx.from_dict(d)
model=json.load(open('work/5889_double_surface_conditional_model.json'));Q=[specialize(x)for x in model['quadrics']];P=specialize(model['P']);B=json.load(open('work/6594_original_nine_flat_B_targets.json'));Bj=[]
for row in B['B_rows']:
 v=zero
 for j,text in enumerate(row):
  for e,c in fmpq_mpoly(text,pc).to_dict().items():v+=ctx.from_dict({tuple(1 if h==j else 0 for h in range(9))+(int(e[1]),):c*3**int(e[0])})
 Bj.append(v)
expected={key:p*W[i]*W[j]for key,(p,i,j)in enumerate((p,i,j)for p in Q for i in range(9)for j in range(i,9))};expected.update({8000+i:P*b for i,b in enumerate(Bj)})
data=Path('work/7124_full495_conditional_B_unscaled_kappa3_allrows.bin').read_bytes();magic,ns,nrows,nt=struct.unpack_from('<IIII',data);assert(magic,ns,nt)==(0x4153344C,1203,3);at=16;keys=list(struct.unpack_from('<'+'I'*(ns+nt),data,at));at+=4*(ns+nt);nm,=struct.unpack_from('<I',data,at);at+=4+8*nm;records=[]
for key in keys:
 nr,=struct.unpack_from('<I',data,at);at+=4;d={}
 for _ in range(nr):
  word,nn=struct.unpack_from('<QI',data,at);at+=12
  for _ in range(nn):
   e,n=struct.unpack_from('<II',data,at);at+=8;c=int(data[at:at+n]);at+=n
   if key in expected:
    ex=tuple((word>>(4*j))&15 for j in range(9))+(e,);assert sum(ex[:9])==4 and e<256;assert ex not in d;d[ex]=c
 if key in expected:
  a=ctx.from_dict(d);b=expected[key];assert bool(a)==bool(b)
  if a:
   ratio=a.leading_coefficient()/b.leading_coefficient();assert ratio and a==ratio*b;records.append({'key':key,'actual_to_old_original_form_QQ_unit':str(ratio)})
  else:records.append({'key':key,'both_zero':True})
assert at==len(data)and len(records)==678
r={'status':'PASS_ALL_ACTUAL675_Q_TIMES_QUADRATIC_SOURCES_AND_THREE_ACTUAL_PB_TARGETS_EXACT_QQ_UNIT_MULTIPLES_OF_BOUND_ORIGINAL_FORMS','all675_actual_Q_source_columns_checked':True,'all3_actual_PB_targets_checked':True,'records':records,'only_nonzero_QQ_constants_in_ratios':True,'original_Q_and_P_G9_binding':'work/7128_fresh_original_full_B_source_binding.json','legacy33_Pf_binding':'work/7126_legacy33_to_original495_exact_binding.json','all495_Pf_fresh_bytes_binding':'work/7128_fresh_original_full_B_source_binding.json','seconds':time.monotonic()-start};Path('work/7153_actual_Q_and_PB_original_form_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'])
