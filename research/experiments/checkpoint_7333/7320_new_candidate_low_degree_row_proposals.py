from pathlib import Path
from fractions import Fraction
from math import gcd,lcm,isqrt
from flint import nmod_mat,fmpz_mpoly_ctx
import json,random,time
start=time.monotonic();P=1000000007;bound=isqrt(P//2);ctx=fmpz_mpoly_ctx.get(('k','tau'),ordering='lex');k,t=ctx.gens();SF=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1,k-3,3*k-1]
D=json.load(open('work/7319_current_candidate_anchor_source_frame.json'));frames={}
for rec in D['frame']:
 frames[rec['key']]={}
 for a in rec['values']:
  a['terms']=[(ex&255,ex>>8,int(c))for ex,c in a['numerator_terms']];a['qrat']=Fraction(a['q']);a['pol']=ctx.from_dict({(x,y):c for x,y,c in a['terms']});frames[rec['key']][a['word']]=a
selected=json.load(open('work/7310_selected_new_row_candidates.json'));finite=json.load(open('work/7310_current_candidate_finite_matrix.json'));fv=dict(zip(finite['word_rows'],finite['row_values']));fk={key:i for i,key in enumerate(finite['keys'])}
def factors(K,T):return [K,T,T-2,T-4,K*K-K*T+2*K+1,K-1,K+1,(K+5)*T-6*K+6,(5*K+1)*T+6*K-6,K-2,2*K-1,K-8,8*K-1,K-3,3*K-1]
def evaluate(key,word,K,T,kp,tp,sf):
 a=frames[key].get(word)
 if not a:return 0
 q=a['qrat'];value=q.numerator*pow(q.denominator,-1,P)%P
 for f,e in zip(sf,a['powers']):value=value*pow(f,e,P)%P
 return value*sum((c%P)*kp[x]%P*tp[y]for x,y,c in a['terms'])%P
def point(K,T):
 sf=[x%P for x in factors(K,T)]
 if any(x==0 for x in sf):return None
 return [pow(K,i,P)for i in range(256)],[pow(T,i,P)for i in range(256)],sf
kp,tp,sf=point(5,7)
for key,values in frames.items():
 for word in values:assert evaluate(key,word,5,7,kp,tp,sf)==fv[word][fk[key]]
def reconstruct(a):
 if not a:return Fraction(0)
 r0,r1=P,a;t0,t1=0,1
 while abs(r1)>bound:q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
 if t1==0 or abs(t1)>bound or gcd(r1,t1)!=1:return None
 q=Fraction(r1,t1)
 return q if(q.numerator-a*q.denominator)%P==0 else None
def anchor_ZZ(c,ells):
 for key in c['anchor_source_keys']:
  pairs=[(E,frames[key][w])for w,E in zip(c['rows'],ells)if E and w in frames[key]]
  if not pairs:continue
  minimum=[min(a['powers'][i]for E,a in pairs)for i in range(15)];K=lcm(*(a['qrat'].denominator for E,a in pairs));total=ctx.constant(0)
  for E,a in pairs:
   v=E*a['pol']*(K//a['qrat'].denominator*a['qrat'].numerator)
   for f,e,m in zip(SF,a['powers'],minimum):v*=f**(e-m)
   total+=v
  if total:return False
 return True
records=[]
for cid,c in enumerate(selected):
 found=None;trace=[];n=len(c['rows']);anchors=c['anchor_source_keys'];rng=random.Random(7320+cid)
 for degree in range(7):
  monos=[(a,d-a)for d in range(degree+1)for a in range(d+1)];nv=n*len(monos);samples=(nv+n-2)//(n-1)+5;A=[]
  for sample in range(samples):
   while True:
    K=rng.randrange(4,200);T=rng.randrange(5,200);pnt=point(K,T)
    if pnt:break
   kp,tp,sf=pnt;monvals=[kp[a]*tp[b]%P for a,b in monos]
   for key in anchors:
    values=[evaluate(key,w,K,T,kp,tp,sf)for w in c['rows']];A.append([v*m%P for v in values for m in monvals])
  N,dim=nmod_mat(A,P).nullspace();trace.append(dict(degree=degree,samples=samples,nullity=dim));print('MODULAR_PROPOSAL',cid,'degree',degree,'nullity',dim,flush=True)
  if not dim:continue
  for jj in range(min(dim,8)):
   qs=[reconstruct(int(N[i,jj]))for i in range(nv)]
   if any(q is None for q in qs):continue
   den=lcm(*(q.denominator for q in qs));ints=[q.numerator*(den//q.denominator)for q in qs];common=gcd(*ints);ints=[x//common for x in ints];first=next(x for x in ints if x)
   if first<0:ints=[-x for x in ints]
   ells=[ctx.from_dict({m:ints[i*len(monos)+j]for j,m in enumerate(monos)if ints[i*len(monos)+j]})for i in range(n)]
   if not anchor_ZZ(c,ells):continue
   found=dict(candidate_index=cid,rows=c['rows'],anchor_source_keys=anchors,degree=degree,coefficients=[str(E)for E in ells],all_source_anchor_ZZ_identities_checked=len(anchors),all_actual_augmented_columns_checked=False);break
  if found:break
 records.append(dict(candidate_index=cid,support=n,trace=trace,exact_source_anchor_proposal=found))
 if found:print('EXACT_SOURCE_ANCHOR_PROPOSAL',cid,found['coefficients'],flush=True)
report=dict(status='LOW_DEGREE_FINITE_PROPOSALS_QQ_RECONSTRUCTED_AND_INDEPENDENT_ALL_SOURCE_ANCHOR_ZZ_CHECKED_FULL_AUGMENTED_PENDING',actual_frame_all_values_independently_match_finite_point=True,records=records,seconds=time.monotonic()-start,scope='Source-anchor proposals only. Need every actual source AND target integer row identity before projection or AS conclusion.');Path('work/7320_seven_low_degree_modular_row_proposals.json').write_text(json.dumps(report,indent=2)+'\n')
valid=[r['exact_source_anchor_proposal']for r in records if r['exact_source_anchor_proposal']];lines=[str(len(valid))]
for r in valid:
 nz=[i for i,s in enumerate(r['coefficients'])if s!='0'];drop=nz[0];lines.append(f'{len(r["rows"])} {r["rows"][drop]}')
 for word,N in zip(r['rows'],r['coefficients']):lines.append(str(word)+' 1 '+N.replace(' ','')+' '+' '.join(['0']*15))
Path('work/7320_seven_proposed_literal_row_relations.txt').write_text('\n'.join(lines)+'\n');print('DONE_EXACT_ANCHOR_PROPOSALS',len(valid),'seconds',report['seconds'],flush=True)
