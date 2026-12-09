from pathlib import Path
import json,gzip,time,itertools,sys
import sympy as s
from flint import fmpq_poly,nmod_mat,fmpq
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
st=time.monotonic();ell=s.Symbol('ell');meta=json.loads(Path('work/3326_formIII_primitive_sparse_kernel.json').read_text());B=s.Matrix([[s.sympify(c)for c in row]for row in meta['kernel_polynomial']]);nn=native_pfaffians(B,(ell,),());ctx=nn['context'];g=ctx.gens();C=nn['C'];pfs=[p for ix,p in nn['sources']];indices=[ix for ix,p in nn['sources']];pwhere={ix:i for i,ix in enumerate(indices)};sign=meta['compact_sign'];frame_sign=meta['frame_sign'];cgroups={}
for i in range(12):
 for j in range(12):
  co={}
  for m,c in C[i][j].to_dict().items():
   assert sum(m[:12])==1;k=next(k for k in range(12)if m[k]);co.setdefault(k,{})[int(m[-1])]=c
  cgroups[i,j]={k:fmpq_poly([dd.get(e,0)for e in range(max(dd)+1)])for k,dd in co.items()}
zero=fmpq_poly([]);records=[];count=0

def expansion(I,j,sg=1):
 row={};terms=[]
 for pos,i in enumerate(I):
  if i==j:continue
  ix=tuple(k for k in I if k!=i);pfindex=pwhere[ix];ss=sg*((-1)**pos);terms.append((ss,C[j][i],pfs[pfindex]))
  for k,co in cgroups[j,i].items():
   key=pfindex*12+k;row[key]=row.get(key,zero)+ss*co
 return {k:p for k,p in row.items()if p},terms

def verify_and_save(row,terms,kind,label):
 global count
 total=sum((ss*c*p for ss,c,p in terms),ctx.constant(0));assert not total,(kind,label);count+=1
 if row:
  parities={sign[k%12]*meta['pf_parity'][k//12]for k in row};assert len(parities)==1;parity=parities.pop();records.append({'kind':kind,'label':label,'parity':parity,'weights':{str(k):[str(c)for c in p]for k,p in row.items()}})
 if count%100==0:print('UNIVERSAL_FULL_QQ_IDENTITIES',count,'nonzero_source_rows',len(records),time.monotonic()-st,flush=True)
for I in itertools.combinations(range(12),9):
 for j in I:
  row,terms=expansion(I,j);verify_and_save(row,terms,'duplicate_index',{'I':I,'j':j})
for T in itertools.combinations(range(12),10):
 i0=T[0];I0=tuple(k for k in T if k!=i0);r0,t0=expansion(I0,i0)
 for r,j in enumerate(T[1:],1):
  I=tuple(k for k in T if k!=j);row,terms=expansion(I,j,(-1)**r)
  for k,p in r0.items():row[k]=row.get(k,zero)-p
  row={k:p for k,p in row.items()if p};terms +=[(-ss,c,p)for ss,c,p in t0];verify_and_save(row,terms,'two_expansions',{'T':T,'j':j})
assert count==2574;prime=1000000007;rankreports=[]
for parity in [1,-1]:
 rows=[r for r in records if r['parity']==parity];sources=[(i,j)for i in range(495)for j in range(12)if sign[j]*meta['pf_parity'][i]==parity];where={i*12+j:k for k,(i,j)in enumerate(sources)};M=nmod_mat(len(rows),len(sources),prime)
 for i,r in enumerate(rows):
  for k,co in r['weights'].items():p=fmpq_poly([fmpq(c)for c in co]);v=p(3);M[i,where[int(k)]]=int(v.numerator)*pow(int(v.denominator),-1,prime)%prime
 rank=M.rank();rankreports.append({'parity':parity,'nonzero_rows':len(rows),'source_count':len(sources),'rank_lambda3_GF':rank});print('UNIVERSAL_SOURCE_SYZYGY_RANK',rankreports[-1],time.monotonic()-st,flush=True)
report={'status':'ALL2574_NATIVE_QQ_UNIVERSAL_PF_SYZYGY_IDENTITIES_VERIFIED_NOT_NECESSITY_EXHAUSTION','full_native_QQ_identities':count,'nonzero_source_rows':len(records),'rank_reports_GF_only':rankreports,'rows':records,'seconds':time.monotonic()-st};Path('work/3362_formIII_universal_Pf_syzygies.json.gz').write_bytes(gzip.compress(json.dumps(report,indent=2,default=int).encode()));Path('work/3362_formIII_universal_Pf_syzygies_summary.json').write_text(json.dumps({k:v for k,v in report.items()if k!='rows'},indent=2,default=int)+'\n');print('UNIVERSAL_SYZYGY_GENERATION_COMPLETE',time.monotonic()-st,flush=True)
