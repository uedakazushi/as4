from pathlib import Path
from fractions import Fraction
from math import gcd,isqrt,lcm
from flint import nmod_mat
import json,time,sys,hashlib
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);start=time.monotonic();degree=int(sys.argv[1]);strategy=sys.argv[2];outprefix=sys.argv[3];assert degree in [1,2,3]and strategy in ['unscaled_rows','inverse_first_anchor_known_unit_part'];framepaths=['work/7330_actual_eight_full_source_frame.bin.gz','work/7336_actual_two_counterexample_full_source_frame.bin.gz','work/7339_actual_counterexample1267_full_source_frame.bin.gz'];frame={}
for p in framepaths:frame.update(decode(p))
projected_drops=set(json.load(open('work/7381_independent_unit_row_relations.json'))['drops'])|{4144};assert json.load(open('work/7396_actual_degree3_support14_relation_report.json'))['valid_relations']==1;finite=json.load(open('work/7310_current_candidate_finite_matrix.json'));words=[w for w in finite['word_rows']if w not in ({73729,4114,536936449}|projected_drops)];assert len(words)==269;P=int(sys.argv[4])if len(sys.argv)>4 else 1000000007;assert S.isprime(P);bound=isqrt(P//2);sourcekeys=sorted(frame);monomials=[(a,d-a)for d in range(degree+1)for a in range(d+1)];nm=len(monomials);nv=len(words)*nm;weights={}
def qmod(q):
 assert q.denominator%P,'inadmissible rational denominator';return q.numerator%P*pow(q.denominator,-1,P)%P
def reconstruct(a):
 if not a:return Fraction(0)
 r0,r1=P,a;t0,t1=0,1
 while abs(r1)>bound:q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
 if not t1 or abs(t1)>bound or gcd(r1,t1)!=1:return None
 c=Fraction(r1,t1);return c if(c.numerator-a*c.denominator)%P==0 else None
for w in words:
 a=next((frame[key][w]for key in sourcekeys if w in frame[key]),None);assert a is not None
 minimum=[min(frame[key][w][1][i]for key in sourcekeys if w in frame[key])for i in range(15)];weights[w]=(Fraction(1),[-e for e in minimum])
blocks=[];nrows=0;print('BEGIN_GLOBAL_POLYNOMIAL_COVECTORS',degree,strategy,'variables',nv,flush=True)
for key in sourcekeys:
 entries=[]
 for i,w in enumerate(words):
  if w in frame[key]:
   q,e,N=frame[key][w];g,ge=weights[w];entries.append((i,q*g,[a+b for a,b in zip(e,ge)],N))
 minimum=[min(e[j]for i,q,e,N in entries)for j in range(15)];polys={};monos=set()
 for i,q,e,N in entries:
  f=N
  for F,a,m in zip(sf,e,minimum):f=f*F**(a-m)
  polys[i]=(q,f)
  for ex in f.to_dict():
   for a,b in monomials:monos.add((int(ex[0])+a,int(ex[1])+b))
 order=sorted(monos);blocks.append((key,polys,{ex:nrows+j for j,ex in enumerate(order)}));nrows+=len(order);print('POLYNOMIAL_ANCHOR_BLOCK',key,'rows',len(order),'total',nrows,flush=True)
coefficient_rows=nrows
point_report=json.load(open('work/7370_actual_five_exact_points.json'));assert point_report['status'].startswith('PASS_')and point_report['input_raw_sha256']=='b308d4fd7f40914112ae74e1f693a8a1aebe1b749589340cca63dabf28a27dc2'
four_binding=json.load(open('work/7391_four_more_exact_point_bindings.json'));assert four_binding['status'].startswith('PASS_');point_paths=['work/7348_actual_exact_QQ_closed_matrix.bin.gz']+[x['cache']for x in point_report['points']]+[x['cache']for x in four_binding['points']]+[x['cache']for x in json.load(open('work/7399_extra_two_point_bindings.json'))['points']]
A=nmod_mat(nrows+len(finite['keys'])*len(point_paths),nv,P)
for key,polys,index in blocks:
 for i,(q,f)in polys.items():
  qm=qmod(q)
  for ex,c in f.to_dict().items():
   v=int(c%P)*qm%P
   for mb,(a,b)in enumerate(monomials):A[index[(int(ex[0])+a,int(ex[1])+b)],i*nm+mb]=v
point_source=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(point_source[point_source.index('def decodepoint('):point_source.index('\ndef encode(')]);closed_points=[]
for point_index,path in enumerate(point_paths):
 K,T,PNS,PNT,point_values,point_words=decodepoint(path);assert(PNS,PNT)==(634,3)and [w for w in point_words if w not in projected_drops]==words and set(point_values)==set(finite['keys'])
 sv=[K,T,T-2,T-4,K*K-K*T+2*K+1,K-1,K+1,(K+5)*T-6*K+6,(5*K+1)*T+6*K-6,K-2,2*K-1,K-8,8*K-1,K-3,3*K-1];assert all(x%P for x in sv);mv=[pow(K,a,P)*pow(T,b,P)%P for a,b in monomials];closed_points.append([K,T])
 for i,w in enumerate(words):
  q,e=weights[w];g=qmod(q)
  for f,power in zip(sv,e):g=g*pow(f,power,P)%P
  for j,key in enumerate(finite['keys']):
   v=g*qmod(point_values[key].get(w,Fraction(0)))%P
   for mb,m in enumerate(mv):A[nrows+point_index*len(finite['keys'])+j,i*nm+mb]=v*m%P
 print('EXACT_CLOSED_POINT_ADDED',K,T,flush=True)
print('BEGIN_EXACT_MODULAR_NULLSPACE',A.nrows(),A.ncols(),flush=True);N,dim=A.nullspace();print('GLOBAL_POLYNOMIAL_MODULAR_NULLITY',dim,flush=True);kernel=[[[i,int(N[i,j])]for i in range(nv)if int(N[i,j])]for j in range(dim)];report=dict(status='MODULAR_GLOBAL_POLYNOMIAL_COVECTOR_KERNEL_QQ_RECONSTRUCTION_PENDING',projected_drops=sorted(projected_drops),projected_matrix_full_parent_inverse_still_pending=True,normalization='inverse_anchor_minimum_known_unit_exponents',degree=degree,strategy=strategy,variables=nv,polynomial_coefficient_constraint_rows=coefficient_rows,closed_points=closed_points,finite_full_augmented_constraint_rows=len(finite['keys'])*len(point_paths),point_input_hashes={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in point_paths},source_anchors=sourcekeys,monomials=monomials,prime=P,modular_rank=nv-dim,modular_nullity=dim,complete_modular_kernel=kernel,known_unit_row_weights={str(w):dict(q=str(weights[w][0]),powers=weights[w][1])for w in words},input_frame_hashes={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in framepaths},exact_closed_point_cache_binding='work/7348_actual_exact_closed_matrix_binding.json',all_scalar_and_point_denominators_admissible_at_prime=True,seconds=time.monotonic()-start,scope='Polynomial coefficient constraints on eleven exact source anchors plus full actual augmented exact QQ constraints at twelve admissible parameter points. Every global QQ polynomial covector in the specified row normalization satisfies these rational constraints. Modular rank gives only a characteristic-zero dimension upper bound. No arbitrary modular vector is a characteristic-zero relation.');Path(outprefix+'.json').write_text(json.dumps(report,indent=2)+'\n');accepted=[];failed_reconstruction=0;failed_exact=0
for jj in range(min(dim,16)):
 co=[reconstruct(int(N[i,jj]))for i in range(nv)]
 if any(c is None for c in co):failed_reconstruction+=1;continue
 E=[]
 for i in range(len(words)):
  qs=co[i*nm:(i+1)*nm];den=lcm(*(c.denominator for c in qs));polynomial=ctx.from_dict({m:int(c*den)for m,c in zip(monomials,qs)if c});E.append((den,polynomial))
 good=True
 for key,polys,index in blocks:
  terms=[(q/Fraction(E[i][0]),f*E[i][1])for i,(q,f)in polys.items()if E[i][1]]
  if not terms:continue
  den=lcm(*(q.denominator for q,f in terms));total=ctx.constant(0)
  for q,f in terms:total+=f*(den//q.denominator*q.numerator)
  if total:good=False;break
 if not good:failed_exact+=1;continue
 support=[]
 for i,(den,poly)in enumerate(E):
  if poly:
   q,e=weights[words[i]];support.append(dict(word=words[i],coefficient_q=str(q/den),coefficient_unknown_numerator=str(poly),coefficient_known_factor_powers=e,coefficient_has_one_monomial_known_unit=len(poly.to_dict())==1))
 accepted.append(dict(modular_kernel_column=jj,support=len(support),weights=support,all_source_anchor_ZZ_identities_verified=True,all_actual_augmented_columns_still_pending=True));print('EXACT_GLOBAL_POLYNOMIAL_SOURCE_ANCHOR_COVECTOR',jj,'support',len(support),flush=True)
report.update(status='GLOBAL_POLYNOMIAL_SOURCE_ANCHOR_COVECTORS_ONLY_FULL_ACTUAL_AUGMENTED_CHECK_PENDING',accepted=accepted,failed_rational_reconstruction=failed_reconstruction,failed_exact_anchor_identities=failed_exact,kernel_columns_checked=min(dim,16),unchecked_modular_kernel_columns=max(0,dim-16),seconds=time.monotonic()-start);Path(outprefix+'.json').write_text(json.dumps(report,indent=2)+'\n');print('DONE_GLOBAL_POLYNOMIAL_COVECTORS',degree,strategy,'modular_nullity',dim,'accepted',len(accepted),'seconds',report['seconds'],flush=True)
