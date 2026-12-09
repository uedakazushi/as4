from pathlib import Path
import struct,json,time
from flint import nmod_mat
st=time.monotonic();f=Path('work/3968_t_axis_M4_ZZ.bin').open('rb');rd=lambda:struct.unpack('<I',f.read(4))[0];magic,_,ns,nt=[rd()for _ in range(4)];assert magic==0x4153345A;allcols=[];keys=[]
for j in range(ns+nt):
 key,n=rd(),rd();dd={}
 for k in range(n):
  row,nn=struct.unpack('<QI',f.read(12));cs=list(struct.unpack('<'+'q'*nn,f.read(8*nn)));dd[row]=cs
 keys.append(key);allcols.append(dd)
wV=[0,2,2,1,0,1,1,0,2,2,1,0]
def wt(row):return sum(((row>>(4*j))&15)*wV[j]for j in range(12))%3
p=1009;tv=11

def ev(cs):
 v=0
 for c in reversed(cs):v=(v*tv+c)%p
 return v
reps=[]
for weight,targetidx in [(1,2),(2,1)]:
 columns=[j for j in range(ns)if allcols[j]and {wt(k)for k in allcols[j]}=={weight}];assert all(len({wt(k)for k in dd})<=1 for dd in allcols);columns.sort(key=lambda j:(j>=1170,(j*1103515245+12345)&0x7fffffff));rows=sorted({k for j in columns for k in allcols[j]});assert {wt(k)for k in allcols[ns+targetidx]}=={weight};ds=[{k:ev(c)for k,c in allcols[j].items()}for j in columns];M=nmod_mat([[dd.get(k,0)for dd in ds]for k in rows],p);R,rank=M.rref();cp=[next(j for j in range(len(columns))if R[i,j])for i in range(rank)];basis=[columns[j]for j in cp];mt=nmod_mat([[ev(allcols[j].get(k,[0]))for k in rows]for j in basis],p);RR,rk=mt.rref();assert rk==rank;rp=[next(j for j in range(len(rows))if RR[i,j])for i in range(rank)];br=[rows[j]for j in rp];minor=nmod_mat([[ev(allcols[j].get(k,[0]))for j in basis]for k in br],p);det=int(minor.det());assert det;rhs=nmod_mat([[ev(allcols[ns+targetidx].get(k,[0]))]for k in br],p);sol=minor.solve(rhs)
 for k in rows:assert sum(ev(allcols[j].get(k,[0]))*int(sol[i,0])for i,j in enumerate(basis))%p==ev(allcols[ns+targetidx].get(k,[0]))
 out=Path('work/4007_weight'+str(weight)+'_witness.bin');o=out.open('wb');o.write(struct.pack('<III',0x41533457,rank,len(rows)))
 for j in basis:o.write(struct.pack('<I',keys[j]))
 for k in br:o.write(struct.pack('<Q',k))
 for j in basis+[ns+targetidx]:
  dd=allcols[j];o.write(struct.pack('<I',len(dd)))
  for k,cs in dd.items():
   o.write(struct.pack('<QI',k,len(cs)))
   for c in cs:o.write(struct.pack('<q',c))
 o.close();rep={'weight':weight,'target_L_index':targetidx,'source_rank':rank,'source_basis_keys':[keys[j]for j in basis],'minor_row_keys':br,'prime':p,'point_t':tv,'nonzero_minor_determinant':det,'all_full_GF_target_rows_verified':True,'binary':str(out)};reps.append(rep);print('GF_ONE_PARAMETER_WITNESS_BASIS',weight,rank,'det',det,'seconds',time.monotonic()-st,flush=True)
Path('work/4007_t_axis_witness_bases.json').write_text(json.dumps({'scope':'GF proposals only, no QQ membership from modularzero. Use bases to propose rational source weights then exact original QQ[t] identities REQUIRED.','records':reps,'seconds':time.monotonic()-st},indent=2)+'\n')
