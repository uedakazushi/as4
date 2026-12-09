from pathlib import Path
from fractions import Fraction
from flint import nmod_mat
import flint,json,gzip,hashlib,sys,time,gc
flint.ctx.threads=4
start=time.monotonic();P=int(sys.argv[1]);h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);assert S.isprime(P)
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')])
D=json.load(open(f'work/7584_lazy230_rawdegree6_25anchors_p{P}.json'));current=json.load(open('work/7554_exact_lazy230_domain_block_manifest.json'));words=D['word_rows'];monos=D['monomials'];nv=D['variables'];d=D['nullity'];nm=len(monos);assert len(words)==230 and nm==28 and nv==6440 and d==22 and D['exact_lazy_expression_sha256']==current['expression_sha256']and words==current['expression']['retained_word_rows']
Bfile='work/7447_actual_delta_squared_virtual_source_virtual_source.bin.gz';B2file='work/7487_exact_second_virtual_source.bin.gz'
assert hashlib.file_digest(gzip.open(Bfile,'rb'),'sha256').hexdigest()==D['first_virtual_source_RAW_sha256']and hashlib.file_digest(gzip.open(B2file,'rb'),'sha256').hexdigest()==D['second_virtual_source_RAW_sha256']
B=decode(Bfile)[4000000000];B2=decode(B2file)[4000000000];r1=8858374144;r2=8590983424
bind=json.load(open('work/7589_two_further_exact_point_bindings.json'));assert bind['status'].startswith('PASS_')and bind['input_physical_raw_sha256']==D['input_physical_base_raw_sha256']and len(bind['points'])==2

def qmod(q):
 q=Fraction(q);assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P

N=nmod_mat(nv,d,P)
for j,col in enumerate(D['canonical_rref_kernel']):
 for i,c in col:N[i,j]=c
assert N.rank()==d
M=nmod_mat([[int(i==j)for j in range(d)]for i in range(d)],P);records=[];dim=d
for c in bind['points']:
 path=c['cache'];assert hashlib.file_digest(open(path,'rb'),'sha256').hexdigest()==c['compressed_sha256']and hashlib.file_digest(gzip.open(path,'rb'),'sha256').hexdigest()==c['raw_sha256']
 K,T,ns,nt,C,pwords=decodepoint(path);assert(ns,nt)==(634,3)and(K,T)==(c['kappa'],c['tau'])and set(words)<=set(pwords)
 sv=[int(F(K,T))for F in sf];assert all(f%P for f in sv)
 def ratmod(a):
  if a is None:return 0
  q,e,F=a;v=qmod(q)*(int(F(K,T))%P)%P
  for f,n in zip(sv,e):v=v*pow(f%P,n,P)%P
  return v
 def exactvalue(a):
  if a is None:return Fraction(0)
  q,e,F=a;v=q*int(F(K,T))
  for f,n in zip(sv,e):v*=Fraction(f)**n
  return v
 p1=sv[4]**2%P;p2=sv[1]**2*sv[3]%P;assert ratmod(B[r1])==p1 and ratmod(B2[r2])==p2 and ratmod(B2.get(r1))==0
 bm={w:ratmod(B.get(w))for w in [*words,r2]};b2m={w:ratmod(B2.get(w))for w in words};lm={key:qmod(col.get(r1,0))*pow(p1,-1,P)%P for key,col in C.items()};lm2={key:(qmod(col.get(r2,0))-lm[key]*bm[r2])*pow(p2,-1,P)%P for key,col in C.items()}
 rows=[[(qmod(col.get(w,0))-lm[key]*bm[w]-lm2[key]*b2m[w])%P for w in words]for key,col in C.items()];A=nmod_mat(rows,P);rank=A.rank();source_rank=nmod_mat(rows[:ns],P).rank();mv=[pow(K,a,P)*pow(T,b,P)%P for a,b in monos]
 exact_checks=0
 for key in [211,415,425,list(C)[-1]]:
  row_index=list(C).index(key);qq1=C[key].get(r1,Fraction(0))/exactvalue(B[r1]);qq2=(C[key].get(r2,Fraction(0))-qq1*exactvalue(B.get(r2)))/exactvalue(B2[r2])
  for i,w in enumerate(words):
   q=C[key].get(w,Fraction(0))-qq1*exactvalue(B.get(w))-qq2*exactvalue(B2.get(w));assert qmod(q)==A[row_index,i];exact_checks+=1
 E=nmod_mat(len(words),d,P)
 for j,col in enumerate(D['canonical_rref_kernel']):
  values=[0]*len(words)
  for i,v in col:values[i//nm]=(values[i//nm]+v*mv[i%nm])%P
  for i,v in enumerate(values):E[i,j]=v
 EM=E*M;image=A*EM;F,newdim=image.nullspace();small=nmod_mat([[int(F[i,j])for j in range(newdim)]for i in range(dim)],P);assert image*small==nmod_mat(image.nrows(),newdim,P);M=M*small;assert M.rank()==newdim
 records.append(dict(kappa=K,tau=T,old_nullity=dim,new_nullity=newdim,source_rank=source_rank,augmented_rank=rank,candidate_evaluation_rank=EM.rank(),image_rank=image.rank(),point_compressed_sha256=c['compressed_sha256'],point_raw_sha256=c['raw_sha256'],all637_exact_QQ_columns_used=True,independent_QQ_before_mod_two_block_cell_checks=exact_checks));dim=newdim;print('FRESH_POINT_RESTRICTION',P,K,T,'kernel',dim,'rank',rank,'seconds',time.monotonic()-start,flush=True)
 if dim==0:break
N=N*M;assert N.rank()==dim
if dim:
 T=nmod_mat([[int(N[i,j])for i in range(nv)]for j in range(dim)],P);R,rank=T.rref();assert rank==dim;canonical=[[[i,int(R[j,i])]for i in range(nv)if R[j,i]]for j in range(dim)]
else:canonical=[]
report={k:v for k,v in D.items()if k not in ['canonical_rref_kernel','kernel_canonical_free_coordinate_rows','seconds','scope','status','rank','nullity']};report.update(status='EXACT_LAZY230_DEGREE6_NECESSARY_KERNEL_31_PLUS_TWO_FURTHER_POINT_CONSTRAINTS',nullity=dim,rank=nv-dim,canonical_rref_kernel=canonical,kernel_canonical_free_coordinate_rows=[c[0][0]for c in canonical],further_point_constraints=records,parent_kernel=f'work/7584_lazy230_rawdegree6_25anchors_p{P}.json',parent_nullity=d,all_point_and_coefficient_QQ_denominators_admissible=True,seconds=time.monotonic()-start,scope='Necessary bounded raw total-degree6 QQ covector constraints on exact lazy230. Zero kernel proves bounded-degree absence over QQ; positive modular kernel requires reconstruction and global exact checks. No AS classification conclusion.')
out=Path(f'/tmp/as4-research/7592_lazy230_rawdegree6_33points_p{P}.json');assert not out.exists();out.write_text(json.dumps(report,indent=2)+'\n');link=Path('work')/out.name;assert not link.exists();link.symlink_to(out);print('FRESH_POINT_FINAL_KERNEL',P,dim,report['seconds'],flush=True)
