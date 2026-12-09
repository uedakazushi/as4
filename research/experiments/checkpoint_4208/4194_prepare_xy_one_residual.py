from pathlib import Path
import struct,json,time,hashlib
from flint import nmod_mat
st=time.monotonic();path=Path('work/4193_xy_one_QQ_elimination_state.bin');f=path.open('rb');rd=lambda:struct.unpack('<I',f.read(4))[0];magic,unused,ns,nt=[rd()for _ in range(4)];assert(magic,ns,nt)==(0x41533453,826,3);keys=[];cols=[];values=[];costs=[];rows=set();p=1000000007;point=2
for j in range(ns+nt):
 key,n=rd(),rd();keys.append(key);col={};vals={};termcount=0;degree=0
 for k in range(n):
  row=struct.unpack('<Q',f.read(8))[0];length=rd();parts=f.read(length).decode().split();count=int(parts[0]);cc=list(map(int,parts[1:]));assert count==len(cc);dd={e:c for e,c in enumerate(cc)if c};col[row]=dd;rows.add(row);degree=max(degree,count-1);termcount+=len(dd);vals[row]=sum(c*pow(point,e,p)for e,c in dd.items())%p
 cols.append(col);values.append(vals);costs.append((degree,termcount,n,key))
assert not f.read();rows=sorted(rows);order=sorted(range(ns),key=lambda j:costs[j]);M=nmod_mat([[values[j].get(r,0)for j in order]for r in rows],p);R,rank=M.rref();assert rank==115;bp=[next(j for j in range(ns)if R[i,j])for i in range(rank)];basis=[order[j]for j in bp];MT=nmod_mat([[values[j].get(r,0)for r in rows]for j in basis],p);RT,rk=MT.rref();rp=[next(j for j in range(len(rows))if RT[i,j])for i in range(rank)];minorrows=[rows[j]for j in rp];A=nmod_mat([[values[j].get(r,0)for j in basis]for r in minorrows],p);det=int(A.det());rhs=nmod_mat([[values[j].get(r,0)for j in range(ns,ns+nt)]for r in minorrows],p);sol=A.solve(rhs)
for r in rows:
 for k in range(nt):assert sum(values[j].get(r,0)*int(sol[i,k])for i,j in enumerate(basis))%p==values[ns+k].get(r,0)
selected=basis+list(range(ns,ns+nt));out=Path('work/4194_xy_one_residual.bin')
with out.open('wb')as o:
 o.write(struct.pack('<IIII',0x41533447,rank,len(rows),nt))
 for j in selected:o.write(struct.pack('<I',keys[j]))
 for r in minorrows:o.write(struct.pack('<Q',r))
 for j in selected:
  o.write(struct.pack('<I',len(cols[j])))
  for row,dd in cols[j].items():
   o.write(struct.pack('<QI',row,len(dd)))
   for ex,co in dd.items():
    assert ex<256;ss=str(co).encode();o.write(struct.pack('<II',ex,len(ss)));o.write(ss)
Path('work/4194_xy_one_residual.json').write_text(json.dumps({'status':'GF_ONLY_XY_ONE_RESIDUAL_BASIS_PROPOSAL','rank':rank,'all_rows':len(rows),'prefix_pivots':440,'source_basis_keys':[keys[j]for j in basis],'target_keys':keys[ns:],'minor_row_keys':minorrows,'prime':p,'point':point,'minor_determinant':det,'source_state_sha256':hashlib.file_digest(path.open('rb'),'sha256').hexdigest(),'binary_bytes':out.stat().st_size,'seconds':time.monotonic()-st},indent=2)+'\n');print('XY_ONE_RESIDUAL_READY',rank,len(rows),out.stat().st_size,time.monotonic()-st)
