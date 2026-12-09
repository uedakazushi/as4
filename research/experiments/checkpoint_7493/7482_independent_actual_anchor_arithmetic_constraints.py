from pathlib import Path
from fractions import Fraction
from math import lcm
from flint import fmpz_mpoly,nmod_mat
import json,time,hashlib,gzip,sys
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);start=time.monotonic();base=json.load(open('work/7470_virtual_point_degree3_constraints.json'));P=base['prime'];words=base['word_rows'];monos=base['monomials'];nm=len(monos);nv=base['variables'];dim=base['nullity'];N=nmod_mat(nv,dim,P)
for j,col in enumerate(base['complete_modular_kernel']):
 for i,v in col:N[i,j]=v
assert N.rank()==dim
M=json.load(open('work/7462_actual_virtual_delta_squared_projection_verified_virtual_matrix.json'));binding=json.load(open(M['full_stream_inverse_binding']));assert binding['status'].startswith('PASS_')and M['logical_raw_sha256']==binding['virtual_child_raw_sha256'];B=decode(M['virtual_source_file'])[4000000000];L=decode(M['multipliers_file']);pivot=M['pivot_row']
for path,sha in [(M['virtual_source_file'],M['virtual_source_raw_sha256']),(M['multipliers_file'],M['multipliers_raw_sha256'])]:assert hashlib.file_digest(gzip.open(path,'rb'),'sha256').hexdigest()==sha
kit=json.load(open('work/7372_eight_anchor_sourcekit_binding.json'));origin=json.load(open('work/7330_actual_eight_full_source_frame.json'));assert kit['input_raw_sha256']==origin['frame_raw_sha256'];parent=origin['parent_raw_sha256'];chain=['work/7328_full_actual_three_unit_projection_inverse_binding.json']+base.get('unused_chain',[])+json.load(open('work/7467_exact_virtual_point_operator_cache.json'))['source_frame_chain']
for path in chain:
 d=json.load(open(path));assert d['status'].startswith('PASS_')and d['parent_raw_sha256']==parent;parent=d['child_raw_sha256']
assert parent==M['physical_base_raw_sha256']
def multiply(a,b):return(a[0]*b[0],[x+y for x,y in zip(a[1],b[1])],a[2]*b[2])
def add_terms(terms):
 terms=[v for v in terms if v[0]and v[2]]
 if not terms:return(Fraction(0),[0]*15,ctx.constant(0))
 emin=[min(v[1][i]for v in terms)for i in range(15)];den=lcm(*(v[0].denominator for v in terms));out=ctx.constant(0)
 for q,e,f in terms:
  g=f*int(q*den)
  for F,a,b in zip(sf,e,emin):g*=F**(a-b)
  out+=g
 return(Fraction(1,den),emin,out)
nativepath='work/7480_actual_three_anchor_projection_factorized.bin.gz';native=decode(nativepath);nr=json.load(open('work/7480_actual_three_anchor_projection_report.json'));assert hashlib.file_digest(gzip.open(nativepath,'rb'),'sha256').hexdigest()==nr['output_raw_sha256'];nativechecks=0;native_negatives=0
reports=[];keys=list(map(int,sys.argv[1:]))or[211,216,232,236,243,256,55,223]
for key in keys:
 rec=next(r for r in kit['sources']if r['source']==key);path=rec['cache'];assert hashlib.file_digest(open(path,'rb'),'sha256').hexdigest()==rec['compressed_sha256']and hashlib.file_digest(gzip.open(path,'rb'),'sha256').hexdigest()==rec['raw_sha256'];C=decode(path)[key];lam=L[key].get(pivot,(Fraction(0),[0]*15,ctx.constant(0)));check=[multiply(lam,B[pivot])]
 if pivot in C:q,e,f=C[pivot];check.append((-q,e,f))
 assert not add_terms(check)[2]
 updated={}
 for word in words:
  terms=[]
  if word in C:terms.append(C[word])
  if word in B and lam[0]:q,e,f=multiply(lam,B[word]);terms.append((-q,e,f))
  v=add_terms(terms)
  if v[0]and v[2]:updated[word]=v
 for w in words:
  terms=[]
  if w in updated:terms.append(updated[w])
  if w in native[key]:q,e,f=native[key][w];terms.append((-q,e,f))
  assert not add_terms(terms)[2];nativechecks+=1
 sample=next(w for w in words if w in updated);q,e,f=updated[sample];terms=[(q,e,f+1)];
 if sample in native[key]:a,b,c=native[key][sample];terms.append((-a,b,c))
 assert add_terms(terms)[2];native_negatives+=1
 emin=[min(v[1][i]for v in updated.values())for i in range(15)];polys={};exponents=set()
 for i,w in enumerate(words):
  if w not in updated:continue
  q,e,f=updated[w];assert q.denominator%P
  for F,a,b in zip(sf,e,emin):f*=F**(a-b)
  polys[i]=(q,f)
  for x,y in f.to_dict():
   for a,b in monos:exponents.add((int(x)+a,int(y)+b))
 index={ex:i for i,ex in enumerate(sorted(exponents))};A=nmod_mat(len(index),nv,P)
 for i,(q,f)in polys.items():
  qm=q.numerator%P*pow(q.denominator,-1,P)%P
  for(x,y),c in f.to_dict().items():
   v=int(c%P)*qm%P
   for mb,(a,b)in enumerate(monos):A[index[(int(x)+a,int(y)+b)],i*nm+mb]=v
 image=A*N;D,newdim=image.nullspace();small=nmod_mat(dim,newdim,P)
 for i in range(dim):
  for j in range(newdim):small[i,j]=D[i,j]
 N=N*small;assert N.rank()==newdim;reports.append(dict(source_key=key,coefficient_rows=len(index),old_nullity=dim,new_nullity=newdim,source_compressed_sha256=rec['compressed_sha256']));dim=newdim;print('VIRTUAL_ANCHOR_RESTRICTION',key,'rows',len(index),'newdim',dim,'seconds',time.monotonic()-start,flush=True)
 if not dim:break
r=dict(status='EXACT_VIRTUAL_ANCHOR_POLYNOMIAL_NECESSARY_KERNEL_RESTRICTION',degree=3,prime=P,variables=nv,monomials=monos,word_rows=words,nullity=dim,rank=nv-dim,complete_modular_kernel=[[[i,int(N[i,j])]for i in range(nv)if N[i,j]]for j in range(dim)],actual_native_row_cross_checks=nativechecks,actual_native_nonpivot_plusone_rejections=native_negatives,independent_native_report=nr,anchor_restrictions=reports,full_stream_binding=M['full_stream_inverse_binding'],input_point_constraint_sha256=hashlib.file_digest(open('work/7470_virtual_point_degree3_constraints.json','rb'),'sha256').hexdigest(),physical_ancestry_inverse_chain=chain,seconds=time.monotonic()-start,scope='Exact polynomial source-anchor coefficient constraints plus full augmented rational point necessary constraints. Zero proves no global raw polynomial row relation of total degree at most3. Positive modular kernels are only candidates. No global target membership or AS classification claim.');Path('work/7482_independent_actual_anchor_arithmetic_constraints.json').write_text(json.dumps(r,indent=2)+'\n');print('VIRTUAL260_DEGREE3_NECESSARY_KERNEL',dim,flush=True)
