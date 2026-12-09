from pathlib import Path
from fractions import Fraction
from math import gcd
from flint import fmpz_mpoly
import json,gzip,hashlib,struct,subprocess,time
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);D=json.load(open('work/7545_short_rational_quartic_candidates.json'));assert len(D['candidates'])==23;raw=bytearray(struct.pack('<4I',0x41533456,15,0,23))
def u32(v):raw.extend(struct.pack('<I',v))
def string(v):b=str(v).encode();u32(len(b));raw.extend(b)
for j,c in enumerate(D['candidates']):
 u32(j);u32(len(c['weights']))
 for r in sorted(c['weights'],key=lambda x:x['word']):
  F=fmpz_mpoly(r['N'],ctx);q=Fraction(r['q']);e=[0]*15
  for i,f in enumerate(sf):
   while F.total_degree()>0:
    quo,rem=divmod(F,f)
    if rem:break
    F=quo;e[i]+=1
  co=F.to_dict();content=gcd(*(int(v)for v in co.values()));content=abs(content)*(1 if co[max(co)]>0 else-1);q*=content;F=ctx.from_dict({m:int(v)//content for m,v in co.items()});raw.extend(struct.pack('<Q',r['word']));string(q);raw.extend(struct.pack('<15q',*e));terms=sorted(F.to_dict().items(),reverse=True);u32(len(terms))
  for(x,y),v in terms:u32(int(x)+(int(y)<<8));string(v)
file='work/7549_twenty_three_virtual260_QQ_covector_operators.bin.gz';Path(file).write_bytes(gzip.compress(raw,mtime=0));Bfile='work/7447_actual_delta_squared_virtual_source_virtual_source.bin.gz';br=json.load(open('work/7447_actual_delta_squared_virtual_source_report.json'));prefix='work/7549_twenty_three_lifted_physical261_covectors'
with open(prefix+'.txt','w')as f:subprocess.run(['work/7523_lift_virtual_covectors_to_physical_base',file,Bfile,'8858374144',prefix,br['output_raw_sha256'],hashlib.sha256(raw).hexdigest()],stdout=f,stderr=subprocess.STDOUT,check=True)
V=decode(prefix+'_lifted_covectors.bin.gz');old=decode(file);B=decode(Bfile)[4000000000];native=json.load(open(prefix+'_report.json'));assert hashlib.file_digest(gzip.open(prefix+'_lifted_covectors.bin.gz','rb'),'sha256').hexdigest()==native['lifted_covector_raw_sha256'];pivot=8858374144
frames={};files=['work/7330_actual_eight_full_source_frame.bin.gz','work/7336_actual_two_counterexample_full_source_frame.bin.gz','work/7339_actual_counterexample1267_full_source_frame.bin.gz','work/7487_exact_four_source_contributor_frame.bin.gz','/tmp/as4-research/7535_five_new_full_source_anchors.bin.gz']
for p in files:frames.update(decode(p))
assert len(frames)==20;current=set(map(int,Path('work/7445_current261_word_rows.txt').read_text().split()[1:]));checks=0;negatives=0;pairings=0
for j,col in V.items():
 assert{w:v for w,v in col.items()if w!=pivot}==old[j];terms=[]
 for w,(q,e,N)in col.items():
  if w in B:cq,ce,CN=B[w];terms.append((q*cq,[a+b for a,b in zip(e,ce)],N*CN))
 assert not zz(terms);pairings+=1;good=True
 for key,C in sorted(frames.items()):
  terms=[]
  for w,(q,e,N)in col.items():
   assert w in current
   if w in C:cq,ce,CN=C[w];terms.append((q*cq,[a+b for a,b in zip(e,ce)],N*CN))
  assert not terms or not zz(terms),(j,key);checks+=1
  if key==55:
   w=next(w for w in col if w in C);q,e,N=col[w];cq,ce,CN=C[w];bad=list(terms);bad.append((q*cq,[a+b for a,b in zip(e,ce)],N));assert zz(bad);negatives+=1
 print('PASS_LIFTED_QUARTIC_ALL20_ANCHORS',j,'support',len(col),flush=True)
r=dict(status='PASS_TWENTY_THREE_LATTICE_QUARTIC_QQ_COVECTORS_EXACT_LIFT_ALL20_SOURCE_ANCHOR_ZZ_REAL_PLUSONE_NEGATIVES_FULL634_PLUS3_PENDING',relations=23,all_independent_lifted_B1_pairing_ZZ=pairings,all_original_retained_covector_entries_identical=True,actual_source_anchor_ZZ=checks,actual_source_coefficient_plusone_rejections=negatives,native_lift_report=native,physical_base_raw_sha256='68ca96e40e70b5bc8e5f582a52ef373ffb99791fad49f3802f516f7f716131c1',literal_relation_file=prefix+'_literal_relations.txt',lifted_covector_file=prefix+'_lifted_covectors.bin.gz',seconds=time.monotonic()-start,scope='All20source-anchor polynomial identities and exact covector transport only. Full actual634sources and3targets still need verification; no row projection or AS classification claim.');Path('work/7549_twenty_three_quartic_lifted_anchor_certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],checks,negatives,r['seconds'],flush=True)
