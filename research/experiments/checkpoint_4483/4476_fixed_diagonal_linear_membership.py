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
for step,(key,rk,expected)in enumerate(parent['unit_pivots']):
 pivot=cols.pop(key);c=pivot[rk];assert c;pivot={r:z/c for r,z in pivot.items()};others=list(rows[rk]-{key})
 for r in pivot:rows[r].remove(key)
 for j in others:
  col=cols[j];factor=col[rk]
  for r,z in pivot.items():
   v=col.get(r,fmpq(0))-factor*z
   if v:col[r]=v;rows[r].add(j)
   elif r in col:del col[r];rows[r].remove(j)
sourcekeys=sorted(k for k in cols if k<1665);targets=[1665,1666,1667];rk=sorted({r for col in cols.values()for r in col});p=1000000007
def gf(z):return int(z.numerator)*pow(int(z.denominator),-1,p)%p
M=nmod_mat([[gf(cols[k].get(r,fmpq(0)))for k in sourcekeys+targets]for r in rk],p);R,rank=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rank)];spiv=[j for j in piv if j<len(sourcekeys)];trows=[i for i,j in enumerate(piv)if j>=len(sourcekeys)];members=[all(not R[i,len(sourcekeys)+j]for i in trows)for j in range(3)];report={'at':str(at),'residual_rows':len(rk),'residual_source_columns':len(sourcekeys),'source_rank_GF':len(spiv),'augmented_rank_GF':rank,'target_members_GF':members,'status':'GF_DISCOVERY_ONLY','seconds':time.monotonic()-st};print(report,flush=True)
if all(members):
 B=nmod_mat([[gf(cols[sourcekeys[j]].get(r,fmpq(0)))for j in spiv]for r in rk],p);E,rr=B.transpose().rref();rids=[next(j for j in range(E.ncols())if E[i,j])for i in range(rr)];assert rr==len(spiv);chosen=[sourcekeys[j]for j in spiv];A=fmpq_mat([[cols[k].get(rk[i],fmpq(0))for k in chosen]for i in rids]);T=fmpq_mat([[cols[k].get(rk[i],fmpq(0))for k in targets]for i in rids]);X=A.solve(T,algorithm='dixon');records=[]
 for a,key in enumerate(targets):
  acc={r:-z for r,z in cols[key].items()}
  for j,k in enumerate(chosen):
   mul=X[j,a]
   if mul:
    for r,z in cols[k].items():acc[r]=acc.get(r,fmpq(0))+mul*z
  assert not any(acc.values()),('QQ_IDENTITY_NONZERO',key);records.append({'target_key':key,'coefficients':[str(X[j,a])for j in range(rr)],'rows_checked':len(acc)})
 report.update(status='PASS_FIXED_DIAGONAL_LITERAL_QQ_THREE_LINEAR_NECESSITIES',QQ_records=records,source_basis_keys=chosen,seconds=time.monotonic()-st);print(report['status'],report['seconds'],flush=True)
Path('work/4476_fixed_diagonal_'+str(at).replace('/','_')+'_membership.json').write_text(json.dumps(report,indent=2)+'\n')
