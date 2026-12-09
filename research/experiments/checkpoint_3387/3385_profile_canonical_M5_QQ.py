from pathlib import Path
import json,gzip,time
import sympy as s
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic()
def read(path):
 lines=Path(path).read_text().splitlines();p,n,m=map(int,lines[0].split());rows=[{}for _ in range(n)]
 for line in lines[1:]:i,j,pol=line.split(' ',2);rows[int(i)][int(j)]=list(map(int,pol.strip().strip('[]').split()))
 return p,n,m,rows
p,n,m,A=read('work/3376_PML_canonical_prime1.out.all');q,nn,mm,B=read('work/3377_PML_canonical_prime2.out.all');assert(n,m)==(nn,mm);targets=[i for i,row in enumerate(A)if any(j>=1665 for j in row)];assert len(targets)==17;assert targets==[i for i,row in enumerate(B)if any(j>=1665 for j in row)];pq=p*q;iv=pow(p,-1,q);ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));pf=[fmpq_mpoly(x,ctx)for x in raw['pf']];P=fmpq_mpoly(raw['P'],ctx);forms=[fmpq_mpoly(x,ctx)for x in raw['forms']];keys=raw['source_keys'];source=[pf[k//12]*g[k%12]for k in keys];target=[P*f*f for f in forms];ps=source+target;reports=[];rowsout=[]
for i in targets:
 missing=[];row={};total=ctx.constant(0);dens=s.Integer(1)
 for j in sorted(set(A[i])|set(B[i])):
  aa=A[i].get(j,[]);bb=B[i].get(j,[]);co=[];terms={}
  for e in range(max(len(aa),len(bb))):
   a=aa[e]if e<len(aa)else 0;b=bb[e]if e<len(bb)else 0;c=a+p*((b-a)*iv%q);r=_integer_rational_reconstruction(c,pq,s.ZZ)
   if r is None:missing.append((j,e));co.append('0');continue
   value=fmpq(str(s.QQ.to_sympy(r)));co.append(str(value))
   if value:terms[(0,)*12+(e,)]=value
  if terms:
   row[str(j)]=co
   for c in co:dens=s.ilcm(dens,s.Rational(c).q)
 print('CRT_ROW_PROFILE',i,'missing',len(missing),'denominator_bits',int(dens).bit_length(),'entries',len(row),time.monotonic()-st,flush=True)
 if not missing and int(dens).bit_length()<=2048:
  for j,co in row.items():
   terms={(0,)*12+(e,):fmpq(str(s.Rational(c)*dens))for e,c in enumerate(co)if c!='0'};total+=ctx.from_dict(terms)*ps[int(j)]
 else:total=ctx.constant(1)
 rec={'kernel_row_index':i,'missing_reconstructions':len(missing),'exact_native_QQ_source_target_identity':not missing and not total,'residual_terms':len(total.to_dict()),'weight_entries':len(row)};reports.append(rec);rowsout.append({'kernel_row_index':i,'weights':row});print('CANONICAL_M5_QQ_IDENTITY',rec,time.monotonic()-st,flush=True)
report={'status':'PASS_ALL17_NATIVE_QQ_M5_SOURCE_TARGET_IDENTITIES'if all(r['exact_native_QQ_source_target_identity']for r in reports)else'QQ_RECONSTRUCTION_FAILED_NO_QQ_CLAIM','primes':[p,q],'source_keys':keys,'target_forms_origin':raw['forms_origin'],'source_count':1665,'target_count':14,'reports':reports,'rows':rowsout,'seconds':time.monotonic()-st};Path('work/3385_profile_canonical_M5_QQ.json.gz').write_bytes(gzip.compress(json.dumps(report,indent=2,default=int).encode()));Path('work/3385_profile_canonical_M5_QQ_summary.json').write_text(json.dumps({k:v for k,v in report.items()if k!='rows'},indent=2,default=int)+'\n');print('ALL_CANONICAL_M5_QQ_COMPLETE',report['status'],time.monotonic()-st,flush=True)
