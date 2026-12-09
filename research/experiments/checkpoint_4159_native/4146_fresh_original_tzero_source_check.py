from pathlib import Path
import json,itertools,time,functools,struct,hashlib
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));Qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y'));V=list(ctx.gens()[:12]);x,y=ctx.gens()[-2:];zero=ctx.constant(0);one=ctx.constant(1);src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));sub=V+[x,y,zero];C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 q=sum((fmpq_mpoly(ss,src).compose(*sub)*V[k]for k,ss in enumerate(row)if ss!='0'),zero);C[i][j]=q;C[j][i]=-q
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
Q=[fmpq_mpoly(ss,src).compose(*sub)for ss in Qd['known_six_quadrics']+[v['quadric']for v in Qd['records']]+[Qd['reflected_quadric']]];P=pf(tuple(range(6)));L=[sum((fmpq_mpoly(ss,src).compose(*sub)*V[j]for j,ss in enumerate(row)),zero)for row in D['linear_rows']];pairs=list(itertools.combinations_with_replacement(range(12),2));pfsets=list(itertools.combinations(range(12),8));pc=fmpq_mpoly_ctx.get(('x','y'));f=Path('work/4141_tzero_odd_M4_QQ.bin').open('rb');r32=lambda:struct.unpack('<I',f.read(4))[0];magic,unused,ns,nt=[r32()for _ in range(4)];assert magic==0x41533451 and ns==826 and nt==3
for jj in range(ns+nt):
 key,n=struct.unpack('<II',f.read(8));old={}
 for i in range(n):
  row,nn=struct.unpack('<QI',f.read(12));dd={}
  for k in range(nn):
   ex,a,b=struct.unpack('<IqQ',f.read(20));dd[(ex&255,(ex>>8)&255)]=fmpq(a,b)
  old[row]=pc.from_dict(dd)
 if key<1170:
  qi,mi=divmod(key,78);i,j=pairs[mi];q=Q[qi]*V[i]*V[j]
 elif key<1665:q=pf(pfsets[key-1170])
 else:q=P*L[key-1665]
 groups={}
 for ex,c in q.to_dict().items():
  row=sum(int(ex[j])<<(4*j)for j in range(12));groups.setdefault(row,{})[tuple(map(int,ex[12:]))]=c
 actual={r:pc.from_dict(dd)for r,dd in groups.items()};assert actual==old,('ORIGINAL_SOURCE_MISMATCH',key)
 if jj%150==0:print('FRESH_ORIGINAL_TZERO_QQ_SOURCE_MATCH',jj,key,time.monotonic()-st,flush=True)
assert not f.read();r={'status':'PASS_FRESH_ORIGINAL_N_Q15_PF495_ALL_EXPORTED_ODD_SOURCES_AND_TARGETS','original_source_columns':ns,'target_columns':nt,'QQ_export_sha256':hashlib.sha256(Path('work/4141_tzero_odd_M4_QQ.bin').read_bytes()).hexdigest(),'seconds':time.monotonic()-st};Path('work/4146_fresh_original_tzero_source_check.json').write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
