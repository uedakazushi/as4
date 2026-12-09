from pathlib import Path
import json,gzip,time,sys
import sympy as s
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();lines=Path('work/3359_PML_odd_popov_prime1.out').read_text().splitlines();prime,n,m=map(int,lines[0].split());rows=[{}for _ in range(n)]
for line in lines[1:]:i,j,p=line.split(' ',2);rows[int(i)][int(j)]=list(map(int,p.strip().strip('[]').split()))
lines2=Path('work/3359_PML_odd_popov_prime2.out').read_text().splitlines();prime2,n2,m2=map(int,lines2[0].split());assert(n,m)==(n2,m2);rows2=[{}for _ in range(n)]
for line in lines2[1:]:i,j,p=line.split(' ',2);rows2[int(i)][int(j)]=list(map(int,p.strip().strip('[]').split()))
meta=json.loads(Path('work/3352_PML_odd_M4.json').read_text());raw=json.loads(gzip.decompress(Path('work/3325_formIII_parity_even_normalized.data.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');pf=[fmpq_mpoly(raw['pf'][j],ctx)for j in meta['source_indices']];reports=[];witness=[]
for i,row in enumerate(rows):
 pivot=max(row,key=lambda j:(len(row[j]),j));lc=row[pivot][-1];iv=pow(lc,-1,prime);assert set(row)==set(rows2[i]);iv2=pow(rows2[i][pivot][-1],-1,prime2);crt_inverse=pow(prime,-1,prime2);weights=[];bad=[];total=ctx.constant(0)
 for j,co in row.items():
  terms={}
  for e,c in enumerate(co):
   if not c:continue
   c0=c*iv%prime;c1=rows2[i][j][e]*iv2%prime2;lifted=c0+prime*((c1-c0)*crt_inverse%prime2);rec=_integer_rational_reconstruction(lifted,prime*prime2,s.ZZ)
   if rec is None:bad.append((j,e));continue
   terms[(0,)*12+(e,)]=fmpq(str(s.QQ.to_sympy(rec)))
  w=ctx.from_dict(terms);weights.append([j,str(w)]);total+=w*pf[j]
 ok=not bad and not total;report={'row':i,'pivot':pivot,'rational_reconstruction_missing':len(bad),'exact_QQ_original_source_syzygy':ok,'residual_terms':len(total.to_dict())};reports.append(report);witness.append(weights);print('PML_QQ_LIFT_CHECK',report,time.monotonic()-st,flush=True)
Path('work/3360_lift_PML_odd_popov_CRT_QQ.json').write_text(json.dumps({'status':'EXACT_QQ_SYZYGY_IDENTITIES_VERIFIED'if all(r['exact_QQ_original_source_syzygy']for r in reports)else'GF_RECONSTRUCTION_UNSUCCESSFUL_NO_QQ_CLAIM','reports':reports,'source_indices':meta['source_indices'],'weights':witness,'seconds':time.monotonic()-st},indent=2,default=int)+'\n')
