from pathlib import Path
from fractions import Fraction
from flint import nmod_poly,nmod_mat
import json,gzip,hashlib,sys,time
start=time.monotonic();P=int(sys.argv[1])if len(sys.argv)>1 else 1000000007;K=int(sys.argv[2])if len(sys.argv)>2 else 5;assert K==5
source_text=Path('work/7626_lazy208_rawdegree7_41points_26anchors.py').read_text();argv=sys.argv;sys.argv=['prototype',str(P),'7'];exec(source_text[:source_text.index('cases=list(old')]);sys.argv=argv

def qm(q):q=Fraction(q);assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P

def upoly(F):
 co={}
 for(a,b),v in F.to_dict().items():b=int(b);co[b]=(co.get(b,0)+int(v)*pow(K,int(a),P))%P
 return nmod_poly([co.get(i,0)for i in range(max(co,default=0)+1)],P)
SU=[upoly(F)for F in sf];assert all(SU);zero=(nmod_poly([],P),[0]*15)

def value(a):
 if a is None:return zero
 q,e,F=a;return(upoly(F)*qm(q),list(e))

def product(a,b):return(a[0]*b[0],[x+y for x,y in zip(a[1],b[1])])

def sumterms(terms):
 terms=[a for a in terms if a[0]]
 if not terms:return zero
 emin=[min(e[i]for N,e in terms)for i in range(15)];out=nmod_poly([],P)
 for N,e in terms:
  for F,a,b in zip(SU,e,emin):N*=F**(a-b)
  out+=N
 return(out,emin)

def ratat(a,T):
 N,e=value(a);v=int(N(T))
 for F,b in zip(SU,e):v=v*pow(int(F(T)),b,P)%P
 return v
cases=[c for c in old['cases']if c['kappa']==K]
for bind in ['7517_five_new_exact_point_bindings','7532_one_extra_exact_point_bindings','7567_seven_more_exact_point_bindings','7578_three_fresh_exact_point_bindings','7589_two_further_exact_point_bindings','7624_eight_degree7_exact_point_bindings']:
 d=json.load(open('work/'+bind+'.json'));assert d['status'].startswith('PASS_');cases.extend(dict(kappa=c['kappa'],tau=c['tau'],base_point_cache=c['cache'],base_point_compressed_sha256=c['compressed_sha256'])for c in d['points']if c['kappa']==K)
assert len(cases)==7;pointbases=[];pointcolumns={};pointkeys=[]
for c in cases:
 path=c['base_point_cache'];assert hashlib.file_digest(open(path,'rb'),'sha256').hexdigest()==c['base_point_compressed_sha256'];kval,T,ns,nt,C,ww=decodepoint(path);assert kval==K and(ns,nt)==(634,3);assert all(int(F(T))for F in SU);p1=ratat(B[pivot],T);p2=ratat(B2[r2],T);b={w:ratat(B.get(w),T)for w in [*words,r2]};b2={w:ratat(B2.get(w),T)for w in words};rows=[];keys=list(C)
 for key in keys:
  l1=qm(C[key].get(pivot,0))*pow(p1,-1,P)%P;l2=(qm(C[key].get(r2,0))-l1*b[r2])*pow(p2,-1,P)%P;rows.append([(qm(C[key].get(w,0))-l1*b[w]-l2*b2[w])%P for w in words])
 A=nmod_mat(rows,P);R,rank=A.rref();assert rank==142;pointbases.append((T,[[int(R[i,j])for j in range(len(words))]for i in range(rank)]));pointcolumns[T]={key:row for key,row in zip(keys,rows)};pointkeys.append(T)
 print('FIXED_K_POINT',K,T,rank,flush=True)
a=source_text.index('frames={}');b=source_text.index('for key in keys:',a);exec(source_text[a:b]);polycols=[];checks=0
for key in keys:
 C=frames[key];l1=value(L[key].get(pivot));l2=value(L2[key].get(r2));out={}
 for i,w in enumerate(words):
  terms=[value(C.get(w))];a=product(l1,value(B.get(w)));terms.append((-a[0],a[1]));a=product(l2,value(B2.get(w)));terms.append((-a[0],a[1]));N,e=sumterms(terms)
  if N:out[i]=(N,e)
 if not out:continue
 emin=[min(e[j]for N,e in out.values())for j in range(15)];polys={}
 for i,(N,e)in out.items():
  for F,a,b in zip(SU,e,emin):N*=F**(a-b)
  polys[i]=N
 for T in pointkeys:
  scale=1
  for F,e in zip(SU,emin):scale=scale*pow(int(F(T)),-e,P)%P
  for i in range(len(words)):assert int(polys.get(i,nmod_poly([],P))(T))==pointcolumns[T][key][i]*scale%P;checks+=1
 polycols.append((key,polys))
print('FIXED_K_ALL26_SOURCE_POLYNOMIALS_POINT_CONTROLS',checks,flush=True);attempts=[];chosen=None
for d in [4,6,8,10,12]:
 nv=len(words)*(d+1);blocks=[]
 for T,rows in pointbases:
  mv=[pow(T,a,P)for a in range(d+1)];blocks.extend([v*m%P for v in row for m in mv]for row in rows)
 A=nmod_mat(blocks,P);F,dim=A.nullspace();N=nmod_mat([[int(F[i,j])for j in range(dim)]for i in range(nv)],P);restrictions=[]
 for key,polys in polycols:
  nr=max(F.degree()for F in polys.values())+d+1;A=nmod_mat(nr,nv,P)
  for i,F in polys.items():
   for e in range(F.degree()+1):
    v=int(F[e])
    if v:
     for a in range(d+1):A[e+a,i*(d+1)+a]=v
  image=A*N;Q,newdim=image.nullspace();small=nmod_mat([[int(Q[i,j])for j in range(newdim)]for i in range(dim)],P);N=N*small;restrictions.append(dict(source_key=key,old_nullity=dim,new_nullity=newdim));dim=newdim
  if dim==0:break
 attempts.append(dict(degree=d,variables=nv,nullity=dim,anchor_restrictions=restrictions));print('FIXED_K_UNIVARIATE_NECESSARY_KERNEL',K,d,dim,time.monotonic()-start,flush=True)
 if dim:
  R,rank=nmod_mat([[int(N[i,j])for i in range(nv)]for j in range(dim)],P).rref();assert rank==dim;canonical=[[[i,int(R[j,i])]for i in range(nv)if R[j,i]]for j in range(dim)];chosen=dict(degree=d,variables=nv,nullity=dim,canonical_rref_kernel=canonical,kernel_canonical_free_coordinate_rows=[c[0][0]for c in canonical]);break
result=dict(status='FIXED_KAPPA5_UNIVARIATE_QQ_COVECTOR_NECESSARY_MODULAR_DIAGNOSTIC_ONLY',kappa=K,prime=P,word_rows=words,point_taus=pointkeys,point_control_GF_cell_checks=checks,polynomial_source_anchors=len(polycols),attempts=attempts,positive_kernel=chosen,seconds=time.monotonic()-start,scope='Fixed kappa5 only, raw QQ[tau] covectors on208 specialized two-block source expression. Zero kernels imply bounded absence on this slice; positive modular vectors still require QQ reconstruction and full actual fixed-kappa source+target validation. No all-kappa claim, new unit or classification exclusion.');out=Path(f'/tmp/as4-research/7632_fixed_kappa5_univariate_p{P}.json');assert not out.exists();out.write_text(json.dumps(result,indent=2)+'\n');(Path('work')/out.name).symlink_to(out);print(result['status'],result['seconds'],flush=True)
