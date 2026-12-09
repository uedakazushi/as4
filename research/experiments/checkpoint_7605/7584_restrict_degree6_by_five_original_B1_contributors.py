from pathlib import Path
from fractions import Fraction
from flint import nmod_mat
import json,gzip,hashlib,sys,time,gc
import flint as flintlib
flintlib.ctx.threads=4
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);P=int(sys.argv[1]);assert S.isprime(P);h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')]);old=json.load(open('work/7467_exact_virtual_point_operator_cache.json'));current=json.load(open('work/7554_exact_lazy230_domain_block_manifest.json'));words=current['expression']['retained_word_rows'];assert len(words)==230;degree=int(sys.argv[2])if len(sys.argv)>2 else 4;assert degree in [4,5,6];monos=[(a,d-a)for d in range(degree+1)for a in range(d+1)];nm=len(monos);nv=len(words)*nm;Bfile='work/7447_actual_delta_squared_virtual_source_virtual_source.bin.gz';Lfile='work/7461_actual_exact_multiplier_prepass_multipliers.bin.gz';B=decode(Bfile)[4000000000];L=decode(Lfile);pre=json.load(open('work/7461_actual_exact_multiplier_prepass_report.json'));assert hashlib.file_digest(gzip.open(Bfile,'rb'),'sha256').hexdigest()==pre['virtual_source_raw_sha256']and hashlib.file_digest(gzip.open(Lfile,'rb'),'sha256').hexdigest()==pre['multipliers_raw_sha256'];pivot=8858374144;r2=8590983424;B2file='work/7487_exact_second_virtual_source.bin.gz';L2file='work/7497_actual_second_triangular_multipliers_multipliers.bin.gz';B2=decode(B2file)[4000000000];L2=decode(L2file);second=json.load(open('work/7497_actual_second_triangular_multipliers_report.json'));assert second['parent_raw_sha256']==pre['parent_raw_sha256']and hashlib.file_digest(gzip.open(B2file,'rb'),'sha256').hexdigest()==second['virtual_source_raw_sha256']and hashlib.file_digest(gzip.open(L2file,'rb'),'sha256').hexdigest()==second['multipliers_raw_sha256']
def qmod(q):q=Fraction(q);assert q.denominator%P,'inadmissible exact rational denominator';return q.numerator%P*pow(q.denominator,-1,P)%P
def multiply(a,b):return(a[0]*b[0],[x+y for x,y in zip(a[1],b[1])],a[2]*b[2])
def addterms(terms):
 terms=[a for a in terms if a[0]and a[2]]
 if not terms:return(Fraction(0),[0]*15,ctx.constant(0))
 emin=[min(a[1][i]for a in terms)for i in range(15)];den=1
 for q,e,F in terms:den=lcm(den,q.denominator)
 out=ctx.constant(0)
 for q,e,F in terms:
  f=F*int(q*den)
  for sfactor,a,b in zip(sf,e,emin):f*=sfactor**(a-b)
  out+=f
 return(Fraction(1,den),emin,out)
D=json.load(open(f'work/7582_lazy230_rawdegree6_fresh_p{P}.json'));assert D['degree']==6 and D['word_rows']==words and D['exact_lazy_expression_sha256']==current['expression_sha256'];dim=D['nullity'];N=nmod_mat(nv,dim,P)
for j,col in enumerate(D['canonical_rref_kernel']):
 for i,v in col:N[i,j]=v
framefile='work/7445_actual_five_full_source_frame.bin.gz';R=json.load(open('work/7445_actual_five_full_source_frame.json'));assert R['parent_raw_sha256']==D['input_physical_base_raw_sha256']and hashlib.file_digest(gzip.open(framefile,'rb'),'sha256').hexdigest()==R['frame_raw_sha256'];frames=decode(framefile);keys=[415,528,813,1428,1655];assert set(frames)==set(keys);restrictions=[]
for key in keys:
 col=frames[key];lam=L[key].get(pivot,(Fraction(0),[0]*15,ctx.constant(0)));updated={};lam2=L2[key].get(r2,(Fraction(0),[0]*15,ctx.constant(0)))
 for w in words:
  terms=[]
  if w in col:terms.append(col[w])
  if w in B and lam[0]:q,e,F=multiply(lam,B[w]);terms.append((-q,e,F))
  if w in B2 and lam2[0]:q2,e2,F2=multiply(lam2,B2[w]);terms.append((-q2,e2,F2))
  v=addterms(terms)
  if v[0]and v[2]:updated[w]=v
 if not updated:restrictions.append(dict(source_key=key,coefficient_rows=0,old_nullity=dim,new_nullity=dim));continue
 emin=[min(v[1][i]for v in updated.values())for i in range(15)];polys={};exponents=set()
 for i,w in enumerate(words):
  if w not in updated:continue
  q,e,F=updated[w];assert q.denominator%P
  for f,a,b in zip(sf,e,emin):F*=f**(a-b)
  polys[i]=(q,F)
  for x,y in F.to_dict():
   for a,b in monos:exponents.add((int(x)+a,int(y)+b))
 index={m:i for i,m in enumerate(sorted(exponents))};A=nmod_mat(len(index),nv,P)
 for i,(q,F)in polys.items():
  scalar=qmod(q)
  for(x,y),c in F.to_dict().items():
   v=int(c%P)*scalar%P
   for mb,(a,b)in enumerate(monos):A[index[(int(x)+a,int(y)+b)],i*nm+mb]=v
 image=A*N;D,newdim=image.nullspace();small=nmod_mat([[int(D[i,j])for j in range(newdim)]for i in range(dim)],P);N=N*small;assert N.rank()==newdim;restrictions.append(dict(source_key=key,coefficient_rows=len(index),old_nullity=dim,new_nullity=newdim));dim=newdim;print('INDEPENDENT_PRIME_EXACT_ANCHOR',P,key,'kernel',dim,time.monotonic()-start,flush=True)
 if dim==0:break
if dim:
 T=nmod_mat([[int(N[i,j])for i in range(nv)]for j in range(dim)],P);R,rank=T.rref();assert rank==dim;canonical=[[[i,int(R[j,i])]for i in range(nv)if R[j,i]]for j in range(dim)]
else:canonical=[]
report={k:v for k,v in json.load(open(f'work/7582_lazy230_rawdegree6_fresh_p{P}.json')).items()if k not in ['canonical_rref_kernel','kernel_canonical_free_coordinate_rows','seconds','scope','status','rank','nullity']};report.update(status='EXACT_LAZY230_DEGREE6_31_QQ_POINTS_25_ACTUAL_POLYNOMIAL_SOURCE_ANCHORS_NECESSARY_KERNEL',nullity=dim,rank=nv-dim,canonical_rref_kernel=canonical,kernel_canonical_free_coordinate_rows=[c[0][0]for c in canonical],extra_five_source_anchor_constraints=restrictions,parent_kernel=f'work/7582_lazy230_rawdegree6_fresh_p{P}.json',seconds=time.monotonic()-start,scope='Necessary QQ polynomial degree6 covector constraints; zero proves bounded absence, positive requires rational reconstruction and full actual identities. No classification claim.')
out=Path(f'/tmp/as4-research/7584_lazy230_rawdegree6_25anchors_p{P}.json');assert not out.exists();out.write_text(json.dumps(report,indent=2)+'\n');link=Path('work')/out.name;assert not link.exists();link.symlink_to(out);print('EXTRA_SOURCE_ANCHORS_FINAL_KERNEL',P,dim,report['seconds'],flush=True)
