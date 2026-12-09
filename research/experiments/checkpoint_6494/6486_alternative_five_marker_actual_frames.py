from pathlib import Path
import itertools,json,struct,math,time,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();data=json.load(open('work/6480_k2_five_marker_field_input.json'));ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('tau',));V=list(ctx.gens()[:5]);Q=[fmpq_mpoly(s,ctx)for s in data['quadrics']];Phi=[fmpq_mpoly(s,ctx)for s in data['Phi33']];P=fmpq_mpoly(data['P'],ctx);markers=[fmpq_mpoly(s,ctx)for s in data['marker_linears'][:2]];prime=1000000007;point=17;trials=[]
def monomials(degree):
 return sorted({tuple(t.count(i)for i in range(5))for t in itertools.combinations_with_replacement(range(5),degree)})
def record(p):
 if not p:return{},'1',0,(0,0,0)
 den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));shift=min(int(e[5])for e in p.monoms());out={};degree=0
 for e,c in p.to_dict().items():
  row=sum(int(a)<<(4*j)for j,a in enumerate(e[:5]));a=int(e[5])-shift;out.setdefault(row,{})[a]=int(c)//g;degree=max(degree,a)
 return out,str(den)+'/'+str(g),shift,(degree,len(p),len(out))
for power in [1,2]:
 degree=3*power+1;cols=[];cost=[];meta=[]
 for kind,generators in [('Q',Q),('Phi',Phi)]:
  for e in monomials(degree-(2 if kind=='Q'else 4)):
   mono=ctx.from_dict({e+(0,):1})
   for i,p in enumerate(generators):
    c,u,s,score=record(mono*p);cols.append(c);cost.append(score);meta.append({'source_kind':kind,'generator_index':i,'monomial_exponents':e,'QQscale':u,'tau_power_divided':s})
 ns=len(cols);target_meta=[]
 for p in markers:
  c,u,s,score=record(P**power*p);cols.append(c);target_meta.append({'QQscale':u,'tau_power_divided':s})
 rows=sorted(set().union(*(set(c)for c in cols)));order=sorted(range(ns),key=lambda j:(cost[j][0]//4,(j*2654435761)%4294967296,cost[j]))
 def ev(dd):return sum(c*pow(point,e,prime)for e,c in dd.items())%prime
 values=[{r:ev(dd)for r,dd in c.items()}for c in cols];M=nmod_mat([[values[j].get(r,0)for j in order]for r in rows],prime);rr,rank=M.rref();chosen=[order[next(j for j in range(ns)if rr[i,j])]for i in range(rank)];rt,trank=nmod_mat([[values[j].get(r,0)for r in rows]for j in chosen],prime).rref();assert trank==rank;minor=[rows[next(j for j in range(len(rows))if rt[i,j])]for i in range(rank)];A=nmod_mat([[values[j].get(r,0)for j in chosen]for r in minor],prime);B=nmod_mat([[values[j].get(r,0)for j in range(ns,ns+2)]for r in minor],prime);X=A.inv()*B;passed=nmod_mat([[values[j].get(r,0)for j in chosen]for r in rows],prime)*X==nmod_mat([[values[j].get(r,0)for j in range(ns,ns+2)]for r in rows],prime)
 trial={'P_power':power,'degree':degree,'actual_source_generator_count':ns,'finite_source_rank':rank,'all_word_rows':len(rows),'finite_actual_selected_frame_allrow_targets_in_span':passed,'scope':'Finite diagnostic only, neitherchar0rankupperboundnornegativeproof.','seconds':time.monotonic()-st};trials.append(trial);print('FINITE_POWER_PROBE',trial,flush=True)
 if not passed:continue
 out='work/6486_five_Ppower'+str(power)+'_actual_frame';keys=chosen+[100000,100001];include=chosen+[ns,ns+1]
 with open(out+'.bin','wb')as f:
  f.write(struct.pack('<IIII',0x41533447,rank,len(rows),2));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*rank,*minor))
  for j in include:
   col=cols[j];f.write(struct.pack('<I',len(col)))
   for r,dd in sorted(col.items()):
    f.write(struct.pack('<QI',r,len(dd)))
    for e,c in sorted(dd.items()):assert e<256;s=str(c).encode();f.write(struct.pack('<II',e,len(s)));f.write(s)
 report={'status':'UNTRUSTED_FINITE_GUIDED_ACTUAL_MONOMIAL_SOURCE_FRAME_FOR_P_POWER_MARKERS_NOT_MEMBERSHIP_PROOF','P_power':power,'degree':degree,'selected_actual_sources':[dict(source_key=j,**meta[j])for j in chosen],'source_keys':chosen,'target_keys':[100000,100001],'target_unit_scales':target_meta,'minor_word_rows':minor,'all_word_rows':rows,'frame_sha256':hashlib.sha256(Path(out+'.bin').read_bytes()).hexdigest(),'trials':trials,'scope':'AllselectedsourcesareactualmonomialmultiplesofnecessaryQ/Phi,normalizedonlyQQ/tauunit. Nativeallrowchar0identitiesandfreshsourcebindingmandatory.','seconds':time.monotonic()-st};Path(out+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],out,'seconds',report['seconds'],flush=True);break
Path('work/6486_five_marker_power_probes.json').write_text(json.dumps({'trials':trials},indent=2)+'\n')
