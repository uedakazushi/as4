from pathlib import Path
from fractions import Fraction
from flint import nmod_mat
import json,gzip,struct,hashlib,random,collections,time,sympy as S
start=time.monotonic();basepath='research/experiments/checkpoint_7204/7200_actual_R15_child_finite_matrix.json.gz';D=json.load(gzip.open(basepath,'rt'));P=D['prime'];K=D['kappa'];T=D['tau'];assert(P,K,T)==(1000000007,5,7);sf=[K,T,T-2,T-4,K*K-K*T+2*K+1,K-1,K+1,(K+5)*T-6*K+6,(5*K+1)*T+6*K-6,K-2,2*K-1,K-8,8*K-1,K-3,3*K-1];assert all(x%P for x in sf);kp=[pow(K,i,P)for i in range(256)];tp=[pow(T,i,P)for i in range(256)];M={key:{w:row[j]for w,row in zip(D['word_rows'],D['row_values'])if row[j]}for j,key in enumerate(D['keys'])};words=set(D['word_rows']);hashes={};trace=[]
def bind(path):hashes[path]=hashlib.file_digest(open(path,'rb'),'sha256').hexdigest()
bind(basepath)
def scalar(q,e):
 q=Fraction(q);out=q.numerator*pow(q.denominator,-1,P)%P
 for a,b in zip(sf,e):out=out*pow(a,b,P)%P
 return out
k,t=S.symbols('k tau')
for path in ['work/7209_actual_six_literal_row_relations.txt','work/7223_six_triangular_independent_literal_relations.txt']:
 lines=Path(path).read_text().splitlines();n=int(lines[0]);at=1;bind(path)
 for _ in range(n):
  support,drop=map(int,lines[at].split());at+=1;relation={}
  for _ in range(support):
   a=lines[at].split();at+=1;w=int(a[0]);N=int(S.sympify(a[2],locals={'k':k,'tau':t}).subs({k:K,t:T}));relation[w]=scalar(a[1],map(int,a[3:]))*N%P
  assert relation[drop]and drop in words
  for key,c in M.items():assert sum(a*c.get(w,0)for w,a in relation.items())%P==0,(path,drop,key)
  for c in M.values():c.pop(drop,None)
  words.remove(drop)
 assert at==len(lines)
def compact(path):
 bind(path);b=gzip.open(path,'rb').read();at=0
 def read(n):
  nonlocal at
  out=b[at:at+n];at+=n;assert len(out)==n;return out
 def u32():return struct.unpack('<I',read(4))[0]
 def text():return read(u32()).decode()
 assert u32()==0x41533456 and u32()==15;ns=u32();nt=u32();out={}
 for _ in range(ns+nt):
  key=u32();n=u32();col={}
  for _ in range(n):
   word=struct.unpack('<Q',read(8))[0];q=text();e=struct.unpack('<15q',read(120));nn=u32();num=0
   for _ in range(nn):
    ex=u32();z=int(text());num=(num+z*kp[ex&255]*tp[ex>>8])%P
   v=scalar(q,e)*num%P
   if v:col[word]=v
  assert key not in out;out[key]=col
 assert at==len(b);return ns,nt,out
def same(a,b):return all((a.get(w,0)-b.get(w,0))%P==0 for w in set(a)|set(b))
def step(key,row,cpfile,lmfile,oldfile):
 global M,words
 _,_,cps=compact(cpfile);assert list(cps)==[key];cp=cps[key];p=cp.get(row,0);assert p and row in words and key in M
 if oldfile!='-':
  _,_,old=compact(oldfile);assert same(M[key],old[key])
 else:assert same(M[key],cp)
 _,_,lams=compact(lmfile);assert key not in lams
 for ck,lc in lams.items():
  assert not(set(lc)-{row});a=lc.get(row,0)
  if ck not in M:assert not a;continue
  col=M[ck];assert a==col.get(row,0)*pow(p,-1,P)%P,(ck,key,row)
  if a:
   for w,v in cp.items():
    nv=(col.get(w,0)-a*v)%P
    if nv:col[w]=nv
    else:col.pop(w,None)
  assert not col.get(row,0)
 M.pop(key);words.remove(row);trace.append(dict(pivot_source=key,pivot_row=row,sources=len(M)-3,rows=len(words),all_actual_numeric_multipliers_and_original_destination_checked=True))
prefix='work/7241_actual_eight_source_completion_one_pivot';step(1374,4580184064,prefix+'_literal_pivot.bin.gz',prefix+'_literal_multipliers.bin.gz',prefix+'_original_destination.bin.gz')
for prefix in ['work/7252_actual_first_traced_two_pivot_batch','work/7262_actual_second_traced_batch','work/7276_sampled_source_actual_batch','work/7302_actual_polynomial_division_batch']:
 path=prefix+'_original_keys.txt';a=list(map(int,Path(path).read_text().split()));ns,nt=a[:2];keys=a[2:];assert nt==3 and len(keys)==ns+nt and set(keys)<=set(M);bind(path)
 for key in set(M)-set(keys):assert not M.pop(key)
 path=prefix+'_operators.txt';lines=Path(path).read_text().splitlines();bind(path);assert int(lines[0])==len(lines)-1
 for line in lines[1:]:
  key,row,cp,lm,old=line.split();step(int(key),int(row),cp,lm,old)
keys=sorted(key for key in M if key<6000)+[6000,6001,6002];assert len(keys)==637 and len(words)==280;words=sorted(words);values=[[M[key].get(w,0)for key in keys]for w in words];ns=len(keys)-3;rank=nmod_mat([row[:ns]for row in values],P).rank();aug=nmod_mat(values,P).rank();assert rank==aug
state=dict(status='FINITE_OPERATOR_CHAIN_RECONSTRUCTION_DIAGNOSTIC_ONLY',source='work/7302_actual_polynomial_division_batch_factorized.bin.gz',source_full_byte_inverse_pending_at_reconstruction=True,prime=P,kappa=K,tau=T,source_count=ns,target_count=3,finite_source_rank=rank,finite_augmented_rank=aug,keys=keys,word_rows=words,row_values=values,trace=trace,literal_full_gzip_CRC_checked=True,artifact_hashes=hashes,scope='Finite point diagnostic reconstructed from the old full matrix and actual literal operations. No characteristic-zero rank, relation, membership, or classification claim.');Path('work/7310_current_candidate_finite_matrix.json').write_text(json.dumps(state,indent=2)+'\n')
N,dim=nmod_mat([row[:ns]for row in values],P).transpose().nullspace();B=nmod_mat([[int(N[i,j])for i in range(N.nrows())]for j in range(dim)],P);seen=set();records=[];hist={};rng=random.Random(7310)
for trial in range(24):
 order=list(range(len(words)))
 if trial==1:order.reverse()
 elif trial>1:rng.shuffle(order)
 R,rr=nmod_mat([[int(B[i,j])for j in order]for i in range(dim)],P).rref();assert rr==dim;inverse={j:i for i,j in enumerate(order)};h=collections.Counter()
 for i in range(dim):
  support=sorted(order[j]for j in range(R.ncols())if int(R[i,j]));h[len(support)]+=1
  if not 2<=len(support)<=64 or tuple(support)in seen:continue
  co=[int(R[i,inverse[j]])for j in support];assert all(sum(a*values[j][c]for a,j in zip(co,support))%P==0 for c in range(len(keys)))
  A,ar=nmod_mat([values[j][:ns]for j in support[:-1]],P).rref()
  if ar!=len(support)-1:continue
  anchors=[next(c for c in range(ns)if int(A[j,c]))for j in range(ar)];seen.add(tuple(support));records.append(dict(rows=[words[j]for j in support],anchor_source_keys=[keys[c]for c in anchors],finite_coefficients=co,discovery_order=trial))
 hist[str(trial)]=dict(sorted(h.items()))
records.sort(key=lambda x:(len(x['rows']),x['rows']));selected=records[:3];out=dict(status='FINITE_CANDIDATE_ROW_KERNEL_RREF_NEW_SPARSE_PROPOSALS_ONLY',source_count=ns,rows=len(words),finite_source_rank=rank,finite_augmented_rank=aug,finite_nullity=dim,source_finite_reconstruction='work/7310_current_candidate_finite_matrix.json',support_histograms=hist,candidates=records,selected=selected,seconds=time.monotonic()-start,scope='Finite diagnostic only; every selected proposal still requires characteristic-zero reconstruction and all actual source/target integer identities.');Path('work/7310_new_sparse_row_kernel_inventory.json').write_text(json.dumps(out,indent=2)+'\n');Path('work/7310_selected_new_row_candidates.json').write_text(json.dumps(selected,indent=2)+'\n');needed={}
for rec in selected:
 for key in rec['anchor_source_keys']:needed.setdefault(key,set()).update(rec['rows'])
Path('work/7310_selected_anchor_rows.txt').write_text(str(len(needed))+'\n'+''.join(str(key)+' '+str(len(v))+' '+' '.join(map(str,sorted(v)))+'\n'for key,v in sorted(needed.items())))
print(out['status'],'rank',rank,'rows',len(words),'nullity',dim,'selected_supports',[len(r['rows'])for r in selected], 'seconds',out['seconds'],flush=True)
