from pathlib import Path
import json,struct,math,itertools,time,subprocess
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,fmpq_mat
st=time.monotonic();old=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k',));V=ctx.gens()[:6];x=ctx.gens()[6];zero=ctx.constant(0);pc=fmpq_mpoly_ctx.get(('k','tau'));uc=fmpq_mpoly_ctx.get(('k',))
def spec(text):
 dd={}
 for e,c in fmpq_mpoly(text,old).to_dict().items():ee=tuple(map(int,e[:6]))+(int(e[7]),);dd[ee]=dd.get(ee,fmpq(0))+c*2**int(e[6])
 return ctx.from_dict(dd)
def scalar(text):
 dd={}
 for e,c in fmpq_mpoly(text,pc).to_dict().items():dd[int(e[1])]=dd.get(int(e[1]),fmpq(0))+c*2**int(e[0])
 return fmpq_poly([dd.get(i,0)for i in range(max(dd,default=-1)+1)])
def embed(p):return ctx.from_dict({(0,)*6+(i,):c for i,c in enumerate(p)if c})
def text(p):return str(uc.from_dict({(i,):c for i,c in enumerate(p)if c}))
data=json.load(open('work/5906_conditional_six_free_model.json'));lit=json.load(open('work/5935_six_marker_rank_one_pencil.json'));Q=list(map(spec,data['quadrics']));P=spec(data['P']);markers=list(map(spec,json.load(open('work/5907_six_free_marker_tests.json'))['marker_linears']));K=zero
for j,c in enumerate(lit['K_coefficients']):
 n,d=scalar(c['n']),scalar(c['d']);assert d and d.degree()==0;K+=embed(n/d[0])*V[j]
assert K==(markers[0]+markers[1]/12-markers[2]/6)*fmpq(3,20)
q=[];Dq=fmpq_poly([1])
for r in lit['bad_Pzero_point']:
 n,d=scalar(r['n']),scalar(r['d']);assert d;g=n.gcd(d);n//=g;d//=g;q.append((n,d));Dq=(Dq//Dq.gcd(d))*d
Dq/=Dq.leading_coefficient();assert Dq==fmpq_poly([0,1]);qhat=[n*(Dq//d)for n,d in q];pivot=lit['kernel_pivot'];assert pivot==0 and qhat[pivot]==Dq;assert not P.compose(*([embed(p)for p in qhat]+[x]))
targets=[K*(embed(Dq)*V[r['linear_index']]-embed(qhat[r['linear_index']])*V[pivot])for r in lit['K_times_five_linear_identities']];ids=lit['source_quadric_indices'];assert len(ids)==10
def normalize(p):
 if not p:return p,fmpq(1)
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));return p/g,fmpq(den,g)
def evaluate(p,value):
 dd={}
 for e,c in p.to_dict().items():ee=e[:6]+(0,);dd[ee]=dd.get(ee,fmpq(0))+c*value**int(e[6])
 return ctx.from_dict(dd)
def groups(p):
 out={}
 for e,c in p.to_dict().items():assert sum(e[:6])==2 and c.denominator==1 and e[6]<256;row=sum(int(v)<<(4*j)for j,v in enumerate(e[:6]));out.setdefault(row,{})[int(e[6])]=int(c)
 return out
def write_G(prefix,sources,ts,source_keys,solution=None):
 norm=[normalize(p)for p in sources+ts];polys=[p for p,a in norm];scales=[a for p,a in norm];records=list(map(groups,polys));n=len(sources);nt=len(ts);rows=sorted(set().union(*(set(c)for c in records)));prime=1000000007
 def val(dd):return sum(c*pow(17,e,prime)for e,c in dd.items())%prime
 rr,rank=nmod_mat([[val(records[j].get(r,{}))for r in rows]for j in range(n)],prime).rref();assert rank==n;minor=[rows[next(j for j in range(len(rows))if rr[i,j])]for i in range(n)]
 with open(prefix+'.bin','wb')as f:
  f.write(struct.pack('<IIII',0x41533447,n,len(rows),nt));f.write(struct.pack('<'+'I'*(n+nt),*(source_keys+[7000+j for j in range(nt)])));f.write(struct.pack('<'+'Q'*n,*minor))
  for col in records:
   f.write(struct.pack('<I',len(col)))
   for row,dd in sorted(col.items()):
    f.write(struct.pack('<QI',row,len(dd)))
    for e,c in sorted(dd.items()):s=str(c).encode();f.write(struct.pack('<II',e,len(s)));f.write(s)
 return polys,scales,rows,minor
prefix='work/6467_k2_K_generic_actual_frame';polys,scales,rows,minor=write_G(prefix,[Q[j]for j in ids],targets,ids)
with open(prefix+'_proposal.txt','w')as f:
 for h,record in enumerate(lit['K_times_five_linear_identities']):
  for j,r in enumerate(record['lift']):
   n,d=scalar(r['n'])*Dq*scales[10+h]/scales[j],scalar(r['d']);g=n.gcd(d);n//=g;d//=g;f.write('('+text(n)+')/('+text(d)+');\n')
reports=[]
for value,label in [(fmpq(1,2),'half'),(fmpq(13,10),'thirteen_tenths')]:
 qs=[evaluate(p,value)for p in Q];ts=[evaluate(p,value)for p in targets];allrows=sorted(set().union(*(set(groups(normalize(p)[0]))for p in qs+ts)));prime=1000000007
 def v(p,r):
  return sum(int(c.numerator)*pow(int(c.denominator),-1,prime)for e,c in p.to_dict().items()if sum(int(a)<<(4*j)for j,a in enumerate(e[:6]))==r)%prime
 rr,rank=nmod_mat([[v(p,r)for p in qs]for r in allrows],prime).rref();chosen=[next(j for j in range(15)if rr[i,j])for i in range(rank)];pre='work/6467_k2_K_'+label+'_actual_frame';ps,scale,rs,ms=write_G(pre,[qs[j]for j in chosen],ts,chosen)
 def co(p,r):return sum(c for e,c in p.to_dict().items()if sum(int(a)<<(4*j)for j,a in enumerate(e[:6]))==r)
 A=fmpq_mat([[co(p,r)for p in ps[:rank]]for r in ms]);B=fmpq_mat([[co(p,r)for p in ps[rank:]]for r in ms]);X=A.solve(B)
 if fmpq_mat([[co(p,r)for p in ps[:rank]]for r in rs])*X!=fmpq_mat([[co(p,r)for p in ps[rank:]]for r in rs]):
  reports.append({'tau':str(value),'source_count':rank,'all_quadratic_word_rows':len(rs),'status':'EXACT_QQ_ALL_ROW_MEMBERSHIP_REJECTED_FOR_THIS_QUADRIC_SUBSET_NO_POSITIVE_IDENTITY','prefix':pre});continue
 with open(pre+'_proposal.txt','w')as f:
  for h in range(5):
   for j in range(rank):a=X[j,h];f.write('('+str(a.numerator)+')/('+str(a.denominator)+');\n')
 reports.append({'tau':str(value),'source_count':rank,'all_quadratic_word_rows':len(rs),'prefix':pre})
out={'status':'EXACT_GENERIC_K_QUADRIC_PROPOSALS_AND_CLOSED_FIBRE_DIAGNOSTICS_NOT_GLOBAL_NECESSITY','K':str(K),'q_projective_polynomial_coordinates':list(map(text,qhat)),'q_common_denominator':text(Dq),'P_of_qhat_identically_zero':True,'generic_frame':prefix,'fixed_frames':reports,'scope':'Six model only valid after actual rank3 of additional A rows, which FAILS at tau6/7. Allactualsourcebinding and removedsourcecontents and failedclosedfibres remain obligations.','seconds':time.monotonic()-st};Path('work/6467_K_quadric_binding.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
