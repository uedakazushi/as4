from pathlib import Path
from fractions import Fraction
from flint import nmod_mat
import json,gzip,hashlib,sys,time,gc
import flint as flintlib
flintlib.ctx.threads=4
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);P=int(sys.argv[1]);assert S.isprime(P);h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')]);old=json.load(open('work/7467_exact_virtual_point_operator_cache.json'));current=json.load(open('work/7613_exact_lazy208_small_coefficient_domain_block_manifest.json'));words=current['expression']['retained_word_rows'];assert len(words)==208;degree=int(sys.argv[2])if len(sys.argv)>2 else 4;assert degree in [6];monos=[(a,d-a)for d in range(degree+1)for a in range(d+1)];nm=len(monos);nv=len(words)*nm;Bfile='work/7447_actual_delta_squared_virtual_source_virtual_source.bin.gz';Lfile='work/7461_actual_exact_multiplier_prepass_multipliers.bin.gz';B=decode(Bfile)[4000000000];L=decode(Lfile);pre=json.load(open('work/7461_actual_exact_multiplier_prepass_report.json'));assert hashlib.file_digest(gzip.open(Bfile,'rb'),'sha256').hexdigest()==pre['virtual_source_raw_sha256']and hashlib.file_digest(gzip.open(Lfile,'rb'),'sha256').hexdigest()==pre['multipliers_raw_sha256'];pivot=8858374144;r2=8590983424;B2file='work/7487_exact_second_virtual_source.bin.gz';L2file='work/7497_actual_second_triangular_multipliers_multipliers.bin.gz';B2=decode(B2file)[4000000000];L2=decode(L2file);second=json.load(open('work/7497_actual_second_triangular_multipliers_report.json'));assert second['parent_raw_sha256']==pre['parent_raw_sha256']and hashlib.file_digest(gzip.open(B2file,'rb'),'sha256').hexdigest()==second['virtual_source_raw_sha256']and hashlib.file_digest(gzip.open(L2file,'rb'),'sha256').hexdigest()==second['multipliers_raw_sha256']
rowweights=json.load(open('work/7561_lazy230_pool_unit_row_weights.json'));assert rowweights['exact_lazy_expression_sha256']==current['expression']['parent_expression_sha256'];G={int(w):(Fraction(a['q']),a['powers'])for w,a in rowweights['scales'].items()if int(w)in set(words)}
cases=list(old['cases'])
for bind in ['work/7517_five_new_exact_point_bindings.json','work/7532_one_extra_exact_point_bindings.json','work/7567_seven_more_exact_point_bindings.json','work/7578_three_fresh_exact_point_bindings.json','work/7589_two_further_exact_point_bindings.json','work/7624_eight_degree7_exact_point_bindings.json']:
 d=json.load(open(bind));assert d['status'].startswith('PASS_');cases.extend(dict(kappa=c['kappa'],tau=c['tau'],base_point_cache=c['cache'],base_point_compressed_sha256=c['compressed_sha256'])for c in d['points'])
assert len(cases)==41

def qmod(q):q=Fraction(q);assert q.denominator%P,'inadmissible exact rational denominator';return q.numerator%P*pow(q.denominator,-1,P)%P
blocks=[];pointrecords=[]
for c in cases:
 path=c['base_point_cache'];assert hashlib.file_digest(open(path,'rb'),'sha256').hexdigest()==c['base_point_compressed_sha256'];K,T,ns,nt,C,pwords=decodepoint(path);assert(ns,nt)==(634,3)and set(words)<=set(pwords);sv=[int(F(K,T))for F in sf];assert all(f%P for f in sv)
 def evaluate(a):
  if a is None:return Fraction(0)
  q,e,F=a;v=q*int(F(K,T))
  for f,n in zip(sv,e):v*=Fraction(f)**n
  return v
 if 'virtual_source_values'in c:b={int(w):Fraction(q)for w,q in c['virtual_source_values'].items()};lam={int(k):Fraction(q)for k,q in c['multipliers'].items()}
 else:b={w:evaluate(B.get(w))for w in [*words,r2]};lam={key:evaluate(col.get(pivot))for key,col in L.items()}
 bm={w:qmod(b.get(w,0))for w in [*words,r2]};lm={key:qmod(lam.get(key,0))for key in C}
 def ratmod(v):
  if v is None:return 0
  q,e,F=v;out=qmod(q)*(int(F(K,T))%P)%P
  for f,n in zip(sv,e):out=out*pow(f%P,n,P)%P
  return out
 b2={w:ratmod(B2.get(w))for w in words};p2=sv[1]**2*sv[3]%P;assert ratmod(B2[r2])==p2;inv2=pow(p2,-1,P);lm2={key:(qmod(C[key].get(r2,0))-lm[key]*bm[r2])*inv2%P for key in C};rows=[[(qmod(C[key].get(w,0))-lm[key]*bm[w]-lm2[key]*b2[w])%P for w in words]for key in C];gmod={}
 for w,(q,e)in G.items():
  v=qmod(q)
  for f,n in zip(sv,e):v=v*pow(f%P,n,P)%P
  gmod[w]=v
 rows=[[v*gmod[w]%P for w,v in zip(words,row)]for row in rows];A=nmod_mat(rows,P);R,rank=A.rref();mv=[pow(K,a,P)*pow(T,b,P)%P for a,b in monos]
 if(K,T)==(5,7):assert rank==142

 for i in range(rank):blocks.append([int(R[i,j])*m%P for j in range(len(words))for m in mv])
 pointrecords.append(dict(kappa=K,tau=T,augmented_rank=rank,cache_compressed_sha256=c['base_point_compressed_sha256']));print('INDEPENDENT_PRIME_POINT',P,K,T,rank,flush=True)
A=nmod_mat(blocks,P);full,dim=A.nullspace();N=nmod_mat([[int(full[i,j])for j in range(dim)]for i in range(nv)],P);del full,A,blocks,rows,R,C;gc.collect();print('INDEPENDENT_PRIME_POINT_KERNEL',P,dim,time.monotonic()-start,flush=True)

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
frames={};framefiles=[('work/7445_actual_five_full_source_frame.bin.gz','work/7445_actual_five_full_source_frame.json'),('/tmp/as4-research/7595_actual_source260_full_physical261.bin.gz','work/7595_source260_full_physical261_binding.json'),('work/7330_actual_eight_full_source_frame.bin.gz','work/7330_actual_eight_full_source_frame.json'),('work/7336_actual_two_counterexample_full_source_frame.bin.gz','work/7336_actual_two_counterexample_full_source_frame.json'),('work/7339_actual_counterexample1267_full_source_frame.bin.gz','work/7339_actual_counterexample1267_full_source_frame.json'),('work/7487_exact_four_source_contributor_frame.bin.gz','work/7484_four_contributor_physical261_binding.json'),('/tmp/as4-research/7535_five_new_full_source_anchors.bin.gz','work/7535_five_new_full_source_anchors_binding.json')]
for path,cert in framefiles:
 d=json.load(open(cert));assert hashlib.file_digest(gzip.open(path,'rb'),'sha256').hexdigest()==d['frame_raw_sha256'];frames.update(decode(path))
keys=[211,216,232,236,243,256,55,223,353,1196,1267,402,425,444,477,552,963,1287,1441,1580,415,528,813,1428,1655,260];assert set(keys)==set(frames);restrictions=[]
for key in keys:
 col=frames[key];lam=L[key].get(pivot,(Fraction(0),[0]*15,ctx.constant(0)));updated={};lam2=L2[key].get(r2,(Fraction(0),[0]*15,ctx.constant(0)))
 for w in words:
  terms=[]
  if w in col:terms.append(col[w])
  if w in B and lam[0]:q,e,F=multiply(lam,B[w]);terms.append((-q,e,F))
  if w in B2 and lam2[0]:q2,e2,F2=multiply(lam2,B2[w]);terms.append((-q2,e2,F2))
  v=addterms(terms)
  if v[0]and v[2]:g,ge=G[w];updated[w]=(v[0]*g,[a+b for a,b in zip(v[1],ge)],v[2])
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
T=nmod_mat([[int(N[i,j])for i in range(nv)]for j in range(dim)],P);R,rank=T.rref();assert rank==dim;canonical=[[[i,int(R[j,i])]for i in range(nv)if R[j,i]]for j in range(dim)];report=dict(status='EXACT_LAZY208_BOUNDED_COVECTOR_NECESSARY_KERNEL_FORTYONE_QQ_POINTS_ACTUAL_POLYNOMIAL_ANCHORS',prime=P,degree=degree,word_rows=words,variables=nv,monomials=monos,nullity=dim,rank=nv-dim,canonical_rref_kernel=canonical,kernel_canonical_free_coordinate_rows=[c[0][0]for c in canonical],point_constraints=pointrecords,anchor_constraints=restrictions,input_physical_base_raw_sha256=pre['parent_raw_sha256'],exact_lazy_expression_sha256=current['expression_sha256'],first_virtual_source_RAW_sha256=pre['virtual_source_raw_sha256'],second_virtual_source_RAW_sha256=second['virtual_source_raw_sha256'],first_multiplier_RAW_sha256=pre['multipliers_raw_sha256'],second_multiplier_RAW_sha256=second['multipliers_raw_sha256'],row_normalization='verified_pool_inverse_known_unit_parts',row_weight_file='work/7561_lazy230_pool_unit_row_weights.json',row_weight_sha256=hashlib.file_digest(open('work/7561_lazy230_pool_unit_row_weights.json','rb'),'sha256').hexdigest(),all_point_and_coefficient_QQ_denominators_admissible=True,seconds=time.monotonic()-start,scope='Necessary global bounded-degree QQ covectors in the specified known-unit row normalization for currentexactlazy208only. Positive modular vectors still require QQ reconstruction and all-source/target validation. Current exact primary remains lazy208.');out=Path(f'/tmp/as4-research/7625_lazy208_unitweighted_degree{degree}_p{P}.json');assert not out.exists();out.write_text(json.dumps(report,indent=2)+'\n');link=Path('work')/out.name;assert not link.exists();link.symlink_to(out);print('LAZY208_UNITWEIGHTED_FINAL_KERNEL',P,dim,report['seconds'],flush=True)
