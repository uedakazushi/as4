from pathlib import Path
import json,struct,time,hashlib,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('k',));inv=json.load(open('work/6092_kplusone_closed_exception_factor_inventory.json'));R=fmpq_mpoly(next(f for f,e in inv['records'][0]['factors']if fmpq_mpoly(f,pc).degrees()[0]==67),pc);chosen=None
for prime in[1009,1013,1019,1021,1031]:
 for k in range(2,prime-1):
  if k==prime-1 or(2*k+1)%prime==0 or(k+2)%prime==0 or(k*k+1)%prime==0:continue
  val=R(k)
  if int(val.numerator)%prime==0 and int(val.denominator)%prime:chosen=(prime,k);break
 if chosen:break
assert chosen;prime,k=chosen;
if len(sys.argv)>1:prime,k=1013,int(sys.argv[1])
ki=pow(k,-1,prime);S=(k+2)*(2*k+1)*ki%prime;Q=pow(k+2,3,prime)*ki%prime;U=pow(k+1,2,prime)*ki%prime;print('R67_CONTROL_POINT',prime,k,'invariants',S,Q,U,flush=True);path=Path('work/double_generic_necessity_exact_replay/fresh_selected304.bin');data=path.read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert(magic,n,nr,nt)==(0x41533447,304,494,2);pos=16;keys=list(struct.unpack_from('<'+'I'*(n+nt),data,pos));pos+=4*(n+nt)+8*n;columns=[];rows=set();powers={}
for j in range(n+nt):
 count=struct.unpack_from('<I',data,pos)[0];pos+=4;col={}
 for _ in range(count):
  row,nn=struct.unpack_from('<QI',data,pos);pos+=12;rows.add(row);v=0
  for _ in range(nn):
   e,ln=struct.unpack_from('<II',data,pos);pos+=8;c=int(data[pos:pos+ln]);pos+=ln
   if e not in powers:powers[e]=pow(S,e&255,prime)*pow(Q,(e>>8)&255,prime)*pow(U,(e>>16)&255,prime)%prime
   v+=c*powers[e]
  col[row]=v%prime
 columns.append(col)
 if j%100==0:print('ORIGINAL304_POINT_EVALUATED_COLUMN',j,'seconds',time.monotonic()-start,flush=True)
assert pos==len(data)and len(rows)==494;rows=sorted(rows);AA=[[c.get(r,0)for r in rows]for c in columns];sel=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity_basis300.json'));oldidx=[keys.index(key)for key in sel['source_keys']];old=[[AA[j][rows.index(r)]for r in sel['minor_rows']]for j in oldidx];rank304=nmod_mat(AA[:304],prime).rank();rank300=nmod_mat([AA[j]for j in oldidx],prime).rank();rankminor=nmod_mat(old,prime).rank();rankall=nmod_mat(AA,prime).rank();report={'status':'FINITE_FIELD_R67_ROOT_ORIGINAL304_SOURCE_CONTROL_NOT_CHAR0_PATCH_PROOF','prime':prime,'k':k,'curve_tau':U,'invariant_s_q_u':[S,Q,U],'source_path':str(path),'source_sha256':hashlib.sha256(data).hexdigest(),'original304_rank':rank304,'old300_source_allrows_rank':rank300,'old300_selected_minor_rank':rankminor,'with_both_original_PL_targets_rank':rankall,'seconds':time.monotonic()-start}
if rank304>0 and rankall==rank304:
 T,r=nmod_mat(AA[:304],prime).transpose().rref();ids=[next(j for j in range(304)if T[i,j])for i in range(r)];RR,rr=nmod_mat([AA[j]for j in ids],prime).rref();assert rr==rank304;mr=[next(j for j in range(494)if RR[i,j])for i in range(rank304)];report.update(alternate_basis_size=rank304,alternate_source_keys=[keys[j]for j in ids],alternate_monomial_rows=[rows[j]for j in mr],target_keys=keys[304:])
Path('work/6095_original304_R67_wall_point_control'+('_k'+str(k)if len(sys.argv)>1 else'')+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'304rank',rank304,'old300',rank300,'oldminor',rankminor,'aug',rankall,'seconds',report['seconds'],flush=True)
