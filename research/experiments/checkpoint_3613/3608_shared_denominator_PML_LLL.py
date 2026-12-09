from pathlib import Path
import json,gzip,math,random,time,sys,functools
from flint import fmpz_mat,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();rownumbers=list(map(int,sys.argv[1:]))or[225,60];files=['work/3376_PML_canonical_prime1.out.all','work/3377_PML_canonical_prime2.out.all','work/3433_PML_largeprime_M5.out.all'];data=[]
for fn in files:
 with open(fn)as f:
  p,n,m=map(int,next(f).split());rows={i:{}for i in rownumbers}
  for line in f:
   a,b,pol=line.split(' ',2);i=int(a)
   if i in rows:rows[i][int(b)]=list(map(int,pol.strip().strip('[]').split()))
 data.append((p,rows))
primes=[d[0]for d in data];M=math.prod(primes);CW=[]
for p in primes:m=M//p;CW.append(m*pow(m,-1,p)%M)
raw=json.loads(gzip.decompress(Path('work/3364_PML_preconditioned_native.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('ell',),ordering='lex');g=ctx.gens();pf=[fmpq_mpoly(q,ctx)for q in raw['pf']];P=fmpq_mpoly(raw['P'],ctx);forms=[fmpq_mpoly(q,ctx)for q in raw['forms']];keys=raw['source_keys'];ns=len(keys)
@functools.cache
def ps(j):return pf[keys[j]//12]*g[keys[j]%12]if j<ns else P*forms[j-ns]**2
reports=[];verified=[]
for rownumber in rownumbers:
 base=[rows[rownumber]for p,rows in data];positions=[];residues=[]
 for j in sorted(set().union(*(set(row)for row in base))):
  for e in range(max(len(row.get(j,[]))for row in base)):
   val=sum((row.get(j,[])[e]if e<len(row.get(j,[]))else 0)*w for row,w in zip(base,CW))%M
   if val:positions.append((j,e));residues.append(val)
 uniq=list(dict.fromkeys(c for c in residues if c not in [0,1,M-1]));Ds={1};lll_runs=[];rng=random.Random(3608+rownumber)
 for dim in [12,20,28,36,44]:
  n=min(dim,len(uniq))
  if not n:continue
  for attempt in range(2):
   samples=rng.sample(uniq,n);L=fmpz_mat(n+1,n+1);L[0,0]=1
   for j,c in enumerate(samples):L[0,j+1]=c;L[j+1,j+1]=M
   t=time.monotonic();B=L.lll(delta=0.99,eta=0.51)
   for i in range(min(6,n+1)):
    v=[int(B[i,j])for j in range(n+1)];content=0
    for x in v:content=math.gcd(content,abs(x))
    if content and math.gcd(content,M)==1:v=[x//content for x in v]
    d=v[0]%M
    if d>M//2:d=M-d
    if d and math.gcd(d,M)==1:Ds.add(d)
   lll_runs.append({'dimension':n+1,'seconds':time.monotonic()-t})
  if len(uniq)<dim:break
 candidates=[]
 for d in Ds:
  nums=[(d*c+M//2)%M-M//2 for c in residues];maxbits=max([d.bit_length()]+[abs(n).bit_length()for n in nums]);sumbits=sum(abs(n).bit_length()for n in nums);candidates.append((maxbits,sumbits,d,nums))
 candidates.sort(key=lambda t:t[:3]);rowrep={'row':rownumber,'coefficient_count':len(residues),'modulus_bits':M.bit_length(),'LLL_runs':lll_runs,'distinct_denominators':len(Ds),'best_candidate_profiles':[{'max_integer_bits':a,'sum_integer_bits':b,'denominator_bits':d.bit_length()}for a,b,d,nums in candidates[:5]],'exact_QQ_identity':False};print('SHARED_DENOMINATOR_CANDIDATES',rownumber,rowrep['best_candidate_profiles'],time.monotonic()-st,flush=True)
 for ci,(bits,sumbits,d,nums)in enumerate(candidates[:3]):
  weights={}
  for(j,e),v in zip(positions,nums):
   if v:weights.setdefault(j,{})[e]=v
  if not any(j>=ns for j in weights):continue
  total=ctx.constant(0)
  for j,co in weights.items():total+=ctx.from_dict({(0,)*12+(e,):v for e,v in co.items()})*ps(j)
  print('SHARED_LCD_FULL_QQ_CHECK',rownumber,ci,'maxbits',bits,'LCDbits',d.bit_length(),'residual_terms',len(total),'seconds',time.monotonic()-st,flush=True)
  if not total:
   rowrep.update(exact_QQ_identity=True,chosen_candidate=ci,denominator=str(d),max_integer_bits=bits);verified.append({'row':rownumber,'denominator':str(d),'weights':{str(j):{str(e):str(v)for e,v in co.items()}for j,co in weights.items()}});break
  if time.monotonic()-st>140:break
 reports.append(rowrep)
 if time.monotonic()-st>140:break
out={'status':'SHARED_LCD_LLL_PROPOSALS_AND_ACTUAL_QQ_IDENTITY_CHECKS','primes':primes,'modulus_bits':M.bit_length(),'reports':reports,'verified_rows':verified,'scope':'Only actual QQ zero polynomial identities are adopted. A small LLL vector alone is not a proof. Generic normalized original Pf sources; original-frame mapping still required before new classification theorem.','seconds':time.monotonic()-st};Path('work/3608_shared_LCD_LLL_report.json').write_text(json.dumps(out,indent=2)+'\n');print('SHARED_LCD_DONE','verified',[r['row']for r in verified],'seconds',time.monotonic()-st,flush=True)
