from pathlib import Path
import json,struct,sys,time
from flint import fmpq_mpoly_ctx
st=time.monotonic();blob=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=0

def ui():
 global pos
 v=struct.unpack_from('<I',blob,pos)[0];pos+=4;return v

def uq():
 global pos
 v=struct.unpack_from('<Q',blob,pos)[0];pos+=8;return v
assert ui()==0x4153344B;ui();ns,nt=ui(),ui();assert(ns,nt)==(708,9);cols=[]
for j in range(ns+nt):
 key=ui();d={}
 for i in range(ui()):
  r=uq()
  for k in range(ui()):
   packed=ui();n=ui();c=int(blob[pos:pos+n]);pos+=n;d[r,packed&255,(packed>>8)&255]=c
 cols.append(d)
assert pos==len(blob)
ctx=fmpq_mpoly_ctx.get(('k','tau'));meta=json.load(open('work/5900_conditional_parameter_module.json'));targets=[]
for tm in meta['targets']:
 target={}
 for j,txt in enumerate(tm['linear_coefficients']):
  for(a,b),co in ctx.from_dict({}).__class__(txt,ctx).to_dict().items():
   assert co.denominator==1
   for(r,x,y),v in cols[ns+j].items():key=(r,int(a)+x,int(b)+y);target[key]=target.get(key,0)+int(co)*v
 targets.append({r:c for r,c in target.items()if c})
report={'source_degree_ranges':sorted(set((max(a for r,a,b in d),max(b for r,a,b in d),max(a+b for r,a,b in d))for d in cols[:ns])),'target_degree_ranges':[(max(a for r,a,b in d),max(b for r,a,b in d),max(a+b for r,a,b in d))for d in targets]};print(report,flush=True)
if len(sys.argv)==1:sys.exit()
dk,dt,ek,et,q=map(int,sys.argv[1:]);ymons=[(a,b)for b in range(dt+1)for a in range(dk+1)];emons=[(a,b)for b in range(et+1)for a in range(ek+1)];rows={};nsource=ns*len(ymons)
for j,d in enumerate(cols[:ns]):
 for h,(a,b)in enumerate(ymons):
  col=j*len(ymons)+h
  for(r,x,y),co in d.items():rows.setdefault((r,x+a,y+b),{})[col]=co
for h,(a,b)in enumerate(emons):
 for(r,x,y),co in targets[q].items():rows.setdefault((r,x+a,y+b),{})[nsource+h]=-co
prime=1000000007;out=Path('work/5926_ansatz_'+ '_'.join(sys.argv[1:])+'.bin');ordered=sorted(rows.items(),key=lambda item:(len(item[1]),-item[0][2],-item[0][1],item[0][0]))
with out.open('wb')as f:
 f.write(struct.pack('<IIIII',0x4153414E,nsource+len(emons),nsource,len(rows),prime))
 for row,entries in ordered:
  f.write(struct.pack('<I',len(entries)))
  for col,value in sorted(entries.items()):f.write(struct.pack('<II',col,value%prime))
report.update(status='BOUNDED_PARAMETER_SYZYGY_MODULAR_PROPOSAL_INPUT_ONLY',source_coefficient_monomials=ymons,multiplier_coefficient_monomials=emons,target=q,unknowns=nsource+len(emons),constraints=len(rows),nonzero_entries=sum(map(len,rows.values())),bytes=out.stat().st_size,seconds=time.monotonic()-st)
out.with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
