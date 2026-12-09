from pathlib import Path
import time,json,struct,itertools
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('x','y','z'));prime=1009;xx=2;yy=3;lines=iter(Path('work/4143_tzero_exact_unit_prefix.json.state.txt').read_text().splitlines());header=next(lines).split();assert header[0]=='AS4_QQ_UNIT_STATE';ns,nt=map(int,header[1:]);keys=[];cols=[];vals=[];rowkeys=set();mbits=0
for j in range(ns+nt):
 kind,key,n=next(lines).split();assert kind=='COL';keys.append(int(key));dd={};ev={}
 for k in range(int(n)):
  rk,ss=next(lines).split('\t',1);rk=int(rk);q=fmpq_mpoly(ss,ctx);coefs=[];value=0
  for ex,c in q.to_dict().items():
   assert ex[2]==0;a,b=int(c.numerator),int(c.denominator);mbits=max(mbits,abs(a).bit_length(),b.bit_length());assert abs(a)<2**63 and b<2**64;coefs.append((int(ex[0])|(int(ex[1])<<8),a,b));value=(value+a*pow(b%prime,-1,prime)*pow(xx,int(ex[0]),prime)*pow(yy,int(ex[1]),prime))%prime
  dd[rk]=coefs;ev[rk]=value;rowkeys.add(rk)
 cols.append(dd);vals.append(ev)
try:next(lines);raise AssertionError('trailing state records')
except StopIteration:pass
rows=sorted(rowkeys);M=nmod_mat([[vals[j].get(r,0)for j in range(ns)]for r in rows],prime);RR,rank=M.rref();assert rank==78;cp=[next(j for j in range(ns)if RR[i,j])for i in range(rank)];MT=nmod_mat([[vals[j].get(r,0)for r in rows]for j in cp],prime);RT,rk=MT.rref();assert rk==rank;rp=[next(j for j in range(len(rows))if RT[i,j])for i in range(rank)];br=[rows[j]for j in rp];A=nmod_mat([[vals[j].get(r,0)for j in cp]for r in br],prime);det=int(A.det());assert det;rhs=nmod_mat([[vals[j].get(r,0)for j in range(ns,ns+nt)]for r in br],prime);sol=A.solve(rhs)
for r in rows:
 for tj in range(nt):assert sum(vals[j].get(r,0)*int(sol[i,tj])for i,j in enumerate(cp))%prime==vals[ns+tj].get(r,0)
selected=cp+list(range(ns,ns+nt));out=Path('work/4144_tzero_residual_witness.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533442,rank,len(rows),nt))
 for j in selected:f.write(struct.pack('<I',keys[j]))
 for r in br:f.write(struct.pack('<Q',r))
 for j in selected:
  dd=cols[j];f.write(struct.pack('<I',len(dd)))
  for r,coefs in dd.items():
   f.write(struct.pack('<QI',r,len(coefs)))
   for ex,a,b in coefs:f.write(struct.pack('<IqQ',ex,a,b))
report={'status':'GF_RESIDUAL_WITNESS_PROPOSAL_ONLY','prime':prime,'point':[xx,yy],'rank':rank,'rows':len(rows),'minor_determinant':det,'source_basis_keys':[keys[j]for j in cp],'target_keys':keys[ns:],'minor_row_keys':br,'coefficient_max_bits':mbits,'unit_prefix_steps':482,'binary_bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/4144_tzero_residual_witness_metadata.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
