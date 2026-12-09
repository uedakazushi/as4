from pathlib import Path
import struct,io,json,math,time
from flint import nmod_mat
st=time.monotonic();f=io.BytesIO(Path('work/4348_full_QQ_linear_M4.bin').read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,unused,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344B and ns==1170 and nt==2;cols=[];scales=[]
for j in range(ns+nt):
 key,n=r32(),r32();ts=[]
 for _ in range(n):
  row,nn=r64(),r32()
  for _ in range(nn):
   e,ln=r32(),r32();assert e<256;c=int(f.read(ln));ts.append((row,e,c))
 shift=min((e for row,e,c in ts),default=0);content=math.gcd(*(abs(c)for row,e,c in ts));content=content or 1;cols.append({(row,e-shift):c//content for row,e,c in ts});scales.append({'source_key':key,'removed_q_power':shift,'integer_content':content})
assert not f.read();p=1000000007;rows=sorted({r for col in cols for r in col});A=nmod_mat([[c.get(r,0)%p for c in cols]for r in rows],p);R,rk=A.rref();piv=[next(j for j in range(ns+nt)if R[i,j])for i in range(rk)];targetpiv=[j-ns for j in piv if j>=ns];report={'status':'GF_CONSTANT_LAURENT_Q_WITNESS_PROPOSAL_ONLY','prime':p,'rows':len(rows),'source_columns':ns,'source_rank':rk-len(targetpiv),'augmented_rank':rk,'target_pivots':targetpiv,'seconds':time.monotonic()-st};Path('work/4392_constant_witness_probe.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
if not targetpiv:
 selected=piv;B=nmod_mat([[cols[j].get(r,0)%p for j in selected]for r in rows],p);E,rank=B.transpose().rref();rowids=[next(j for j in range(E.ncols())if E[i,j])for i in range(rank)];assert rank==len(selected);Path('work/4392_constant_witness_basis.json').write_text(json.dumps({'source_column_indices':selected,'coefficient_row_keys':[list(rows[j])for j in rowids],'column_scales':scales},indent=2)+'\n');print('GF_MEMBER_BASIS_EXPORTED',rank,flush=True)
