from pathlib import Path
import json,struct,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau'));k,t=ctx.gens();one=ctx.constant(1)
def write(path,cols,ns,wide=False):
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344D if wide else 0x4153344B,0,ns,len(cols)-ns))
  for j,col in enumerate(cols):
   f.write(struct.pack('<II',j if j<ns else 3000+j-ns,len(col)))
   for row,p in sorted(col.items()):
    f.write(struct.pack('<QI',row,len(p)))
    for ex,c in p.to_dict().items():
     assert c.denominator==1;v=str(c).encode()
     if wide:f.write(struct.pack('<III',int(ex[0]),int(ex[1]),len(v)))
     else:
      assert max(ex)<256;f.write(struct.pack('<II',int(ex[0])|(int(ex[1])<<8),len(v)))
     f.write(v)
def read(path):
 raw=path.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344D;pos=16;cols=[]
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={}
  for _ in range(nr):
   row,nn=struct.unpack_from('<QI',raw,pos);pos+=12;dd={}
   for _ in range(nn):
    a,b,nc=struct.unpack_from('<III',raw,pos);pos+=12;dd[(a,b)]=int(raw[pos:pos+nc]);pos+=nc
   col[row]=ctx.from_dict(dd)
  cols.append((key,col))
 assert pos==len(raw);return ns,cols
def run(name,cols=None,ns=None,budget=10,source=None,wide=False):
 base=Path('work/6374_control_'+name)
 if source is None:source=Path(str(base)+'.bin');write(source,cols,ns,wide)
 with Path(str(base)+'.txt').open('w')as f:subprocess.run(['work/6374_tau_weak_popov_small_leading_coefficient',str(source),str(base),str(budget),'surface','3'],check=True,stdout=f,stderr=subprocess.STDOUT)
 return json.load(open(str(base)+'_report.json')),Path(str(base)+'_module.bin')
F=[{4:t+7,64:one},{4:t+8,64:one}];good={4:one,64:one}
q,p=run('collision_positive',F+[good],2);assert q['all_targets_zero']and q['source_basis_count']==2 and q['source_reductions']>=2
partial,snap=run('partial',F+[good],2,budget=0);assert not partial['all_sources_processed']
resumed,rp=run('resumed',source=snap);assert resumed['all_targets_zero']and p.read_bytes()==rp.read_bytes()
F={4:(k+3)*(t+7),64:one};target={r:(t+2)*v for r,v in F.items()};positive,pp=run('actual_target_positive',[F,target],1);assert positive['all_targets_zero']
mutated=dict(target);mutated[4]+=one;negative,np=run('actual_target_mutation_negative',[F,mutated],1);assert not negative['all_targets_zero']and not negative['target_reports'][0]['zero_remainder']
na,ca=read(pp);nb,cb=read(np);assert na==nb==1 and ca[:na]==cb[:nb]
q,_=run('unlisted_tau_negative',[{4:t+7},{4:one}],1);assert not q['all_targets_zero']
q,_=run('source_k_inverse',[{4:k+3},{4:one}],1);assert q['all_targets_zero']and any(fmpq_mpoly(s,ctx)==k+3 for s in q['source_inverted_coefficient_k_polynomials'])
q,_=run('target_k_inverse',[{4:one},{4:k+3}],1);assert q['all_targets_zero']and any(fmpq_mpoly(s,ctx)==k+3 for s in q['all_inverted_coefficient_k_polynomials']);u=q['target_reports'][0]['exact_unit'];assert fmpq_mpoly(u['coefficient_k_numerator'],ctx)*(k+3)==fmpq_mpoly(u['coefficient_k_denominator'],ctx)
q,wide=run('wide_exponent',[{4:k**300+2,64:one},{4:k**300+2,64:one}],1,wide=True);assert q['all_targets_zero'];nn,cc=read(wide);assert cc[0][1][4]==k**300+2
report={'status':'PASS_TAU_WEAK_POPOV_COLLISION_POSITIVE_ACTUAL_ROW_MUTATION_NEGATIVE_SOURCE_INVARIANCE_RESUME_K_INVERSE_LOGGING_UNLISTED_TAU_AND_WIDE_EXPONENT_CONTROLS','checks':['colliding leading positions require polynomial column reductions and swaps','known combination vanishes','change constant coefficient of one actual target row is rejected through cover powers0..3','negative and positive source basis columns identical','zero-budget snapshot resumes to identical full binary','unlisted tau+7 retained and rejects membership','source k+3 inverse logged','target k+3 inverse and exact unit logged','new0x4153344D supports k-degree300 roundtrip'],'seconds':time.monotonic()-st};Path('work/6374_control_tau_weak_popov_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
