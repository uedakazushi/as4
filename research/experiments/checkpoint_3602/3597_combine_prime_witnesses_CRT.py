from pathlib import Path
import sys,json,math,hashlib,shutil,time
st=time.monotonic();outprefix=sys.argv[1];prefixes=sys.argv[2:];assert prefixes
def read(prefix):
 lines=Path(prefix+'_candidate_weights.txt').read_text().splitlines();p,w,sg,ss,ts=map(int,lines[0].split());at=2;records={}
 while at<len(lines):
  a=lines[at].split();num=int(a[1]);res=int(a[3]);H=list(map(int,lines[at+1].split()));n=int(lines[at+2]);W=dict(tuple(map(int,z.split()))for z in lines[at+3:at+3+n]);at+=3+n
  if res==0:records[num]=(H,W)
 return p,w,sg,ss,ts,lines[1],records
allrows=[read(s)for s in prefixes];first=allrows[0];_,w,sg,ss,ts,tshift,recs=first;primes=[d[0]for d in allrows];M=math.prod(primes);assert len(set(primes))==len(primes)
for pre,d in zip(prefixes,allrows):
 assert d[1:6]==first[1:6] and set(d[6])==set(recs),('INCOMPATIBLE_PRIME_KERNEL',pre)
 for suffix in ['_source_shifts.txt','_target_groups.txt']:assert Path(pre+suffix).read_bytes()==Path(prefixes[0]+suffix).read_bytes()
# A canonical source-pivot/target-free-column basis is used in every characteristic.
for i,p in enumerate(primes):assert math.gcd(p,math.prod(primes[:i]))==1
weights=[];modparts=[]
for p in primes:m=M//p;weights.append(m*pow(m,-1,p)%M)
def crt(vals):return sum(a*b for a,b in zip(vals,weights))%M
out=[f'{M} {w} {sg} {ss} {ts}',tshift]
for number in sorted(recs):
 rows=[d[6][number]for d in allrows];assert len({len(H)for H,W in rows})==1;H=[crt([r[0][j]for r in rows])for j in range(len(rows[0][0]))];keys=sorted(set().union(*(set(W)for H,W in rows)));W=[(k,crt([r[1].get(k,0)for r in rows]))for k in keys];W=[(k,c)for k,c in W if c];out.extend([f'CANDIDATE {number} RESIDUAL 0',' '.join(map(str,H)),str(len(W))]);out.extend(f'{k} {c}'for k,c in W)
Path(outprefix+'_candidate_weights.txt').write_text('\n'.join(out)+'\n')
for suffix in ['_source_shifts.txt','_target_groups.txt']:shutil.copy2(prefixes[0]+suffix,outprefix+suffix)
report={'status':'CRT_COMPOSITE_MODULUS_WITNESSES_NOT_QQ_PROOF','modulus':str(M),'modulus_bits':M.bit_length(),'primes':primes,'candidate_count':len(recs),'inputs':[{'prefix':pre,'witness_sha256':hashlib.sha256(Path(pre+'_candidate_weights.txt').read_bytes()).hexdigest()}for pre in prefixes],'scope':'Canonical field relations aligned by target free-column/source keys. Actual QQ polynomial identity is required after reconstruction.','seconds':time.monotonic()-st};Path(outprefix+'_CRT_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
