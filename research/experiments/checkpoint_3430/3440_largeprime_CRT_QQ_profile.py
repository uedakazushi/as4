from pathlib import Path
import json,gzip,time,math
import sympy as s
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
st=time.monotonic()
def read(path):
 lines=Path(path).read_text().splitlines();p,n,m=map(int,lines[0].split());rows=[{}for _ in range(n)]
 for line in lines[1:]:i,j,pol=line.split(' ',2);rows[int(i)][int(j)]=list(map(int,pol.strip().strip('[]').split()))
 return p,n,m,rows
p,n,m,A=read('work/3376_PML_canonical_prime1.out.all');q,nn,mm,B=read('work/3377_PML_canonical_prime2.out.all');r,nnn,mmm,C=read('work/3433_PML_largeprime_M5.out.all');assert(n,m)==(nn,mm)==(nnn,mmm);PQ=p*q;modulus=PQ*r;invp=pow(p,-1,q);invpq=pow(PQ,-1,r);ids=[i for i,row in enumerate(A)if any(j>=1665 for j in row)];assert ids==[i for i,row in enumerate(B)if any(j>=1665 for j in row)]==[i for i,row in enumerate(C)if any(j>=1665 for j in row)];assert len(ids)==17
ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['ell']),ordering='lex');g=ctx.gens();raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));pf=[fmpq_mpoly(c,ctx)for c in raw['pf']];P=fmpq_mpoly(raw['P'],ctx);forms=[fmpq_mpoly(c,ctx)for c in raw['forms']];keys=raw['source_keys'];ps=[pf[k//12]*g[k%12]for k in keys]+[P*f*f for f in forms];reports=[];witness=[]
for i in ids:
 row={};missing=0;den=1;maxbits=0
 for j in sorted(set(A[i])|set(B[i])|set(C[i])):
  aa,bb,cc=A[i].get(j,[]),B[i].get(j,[]),C[i].get(j,[]);values=[]
  for e in range(max(len(aa),len(bb),len(cc))):
   x=aa[e]if e<len(aa)else 0;y=bb[e]if e<len(bb)else 0;z=cc[e]if e<len(cc)else 0;xy=x+p*((y-x)*invp%q);v=xy+PQ*((z-xy)*invpq%r);a=_integer_rational_reconstruction(v,modulus,s.ZZ)
   if a is None:missing+=1;values.append(fmpq(0));continue
   co=fmpq(str(s.QQ.to_sympy(a)));values.append(co);den=math.lcm(den,int(co.denominator));maxbits=max(maxbits,abs(int(co.numerator)).bit_length(),int(co.denominator).bit_length())
  row[j]=values
 rec={'row':i,'missing':missing,'denominator_bits':den.bit_length(),'max_reconstructed_coefficient_bits':maxbits,'exact_native_QQ_identity':False};print('CRT120_PROFILE',rec,time.monotonic()-st,flush=True)
 if not missing and den.bit_length()<=4096:
  total=ctx.constant(0)
  for j,values in row.items():
   weight=ctx.from_dict({(0,)*12+(e,):int(c*den)for e,c in enumerate(values)if c});total+=weight*ps[j]
  rec['exact_native_QQ_identity']=not total;rec['residual_terms']=len(total.to_dict());print('FULL_QQ_IDENTITY',i,rec['exact_native_QQ_identity'],rec['residual_terms'],time.monotonic()-st,flush=True)
 reports.append(rec)
 if rec['exact_native_QQ_identity']:witness.append({'row':i,'weights':{str(j):list(map(str,co))for j,co in row.items()}})
summary={'status':'EXACT_QQ_LIFTED_KERNEL_IDENTITIES'if all(r['exact_native_QQ_identity']for r in reports)else'PRECISION_PROFILE_NOT_COMPLETE_QQ_PROOF','primes':[p,q,r],'modulus_bits':modulus.bit_length(),'reports':reports,'verified_rows':len(witness),'seconds':time.monotonic()-st};Path('work/3440_largeprime_CRT_QQ_profile.json').write_text(json.dumps(summary,indent=2)+'\n');Path('work/3440_largeprime_CRT_verified_rows.json.gz').write_bytes(gzip.compress(json.dumps({'summary':summary,'rows':witness}).encode()));print('DONE',summary['status'],len(witness),time.monotonic()-st,flush=True)
