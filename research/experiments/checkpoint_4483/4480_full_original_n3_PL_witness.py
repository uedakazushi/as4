from pathlib import Path
import io,struct,gzip,json,time,sys
from flint import fmpq,nmod_mat,fmpq_mat
st=time.monotonic();parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.json'));at=fmpq(sys.argv[1]if len(sys.argv)>1 else'3');f=io.BytesIO(gzip.decompress(Path(parent['source_export']).read_bytes()));r32=lambda:struct.unpack('<I',f.read(4))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x41533451 and ns==826 and nt==3;cols={}
for _ in range(ns+nt):
 key,n=struct.unpack('<II',f.read(8));col={}
 for _ in range(n):
  row,nn=struct.unpack('<QI',f.read(12));z=fmpq(0)
  for _ in range(nn):
   e,a,b=struct.unpack('<IqQ',f.read(20));z+=fmpq(a,b)*at**((e&255)+((e>>8)&255))
  if z:col[row]=z
 cols[key]=col
assert not f.read();rows={}
for key,col in cols.items():
 for row in col:rows.setdefault(row,set()).add(key)
original_cols={k:dict(c)for k,c in cols.items()}
for step,(key,rk,expected)in enumerate([]):
 pivot=cols.pop(key);c=pivot[rk];assert c;pivot={r:z/c for r,z in pivot.items()};others=list(rows[rk]-{key})
 for r in pivot:rows[r].remove(key)
 for j in others:
  col=cols[j];factor=col[rk]
  for r,z in pivot.items():
   v=col.get(r,fmpq(0))-factor*z
   if v:col[r]=v;rows[r].add(j)
   elif r in col:del col[r];rows[r].remove(j)

raw=original_cols;prior=json.load(open('work/4476_fixed_diagonal_3_membership.json'));chosen=[int(row[0])for row in parent['unit_pivots']]+prior['source_basis_keys'];assert len(chosen)==len(set(chosen))==555;targets=[1665,1666,1667];rk=sorted({r for col in raw.values()for r in col});p=1000000007
def gf(z):return int(z.numerator)*pow(int(z.denominator),-1,p)%p
B=nmod_mat([[gf(raw[k].get(r,fmpq(0)))for r in rk]for k in chosen],p);E,rank=B.rref();assert rank==555;rids=[next(j for j in range(E.ncols())if E[i,j])for i in range(rank)];A=fmpq_mat([[raw[k].get(rk[i],fmpq(0))for k in chosen]for i in rids]);T=fmpq_mat([[raw[k].get(rk[i],fmpq(0))for k in targets]for i in rids]);X=A.solve(T,algorithm='dixon');records=[]
for a,key in enumerate(targets):
 acc={r:-z for r,z in raw[key].items()}
 for j,k in enumerate(chosen):
  mul=X[j,a]
  if mul:
   for r,z in raw[k].items():acc[r]=acc.get(r,fmpq(0))+mul*z
 assert not any(acc.values());records.append({'target_key':key,'coefficients':[str(X[j,a])for j in range(rank)],'rows_checked':len(acc)})
out={'status':'PASS_FULL_ORIGINAL_FIXED_N3_QQ_THREE_PL_IDENTITIES','source_basis_keys':chosen,'records':records,'seconds':time.monotonic()-st};Path('work/4480_full_original_n3_PL_literal.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
