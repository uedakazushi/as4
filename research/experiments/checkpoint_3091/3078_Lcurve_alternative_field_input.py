from pathlib import Path
p=Path('work/3068_raw_Lcurve_unit_module.py').read_text();exec(compile(p[:p.index('pending=[')],'Lcurve_sources','exec'))
from flint import nmod_mat,fmpz
with gzip.open('work/3068_Lcurve_univariate_unit_module.binary.gz','rb')as st:
 first=pickle.load(st);basis=[]
 for i in range(first['basis_count']):
  packed,x,e,loc=pickle.load(st);basis.append(Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc))
 pending=[]
 for i in range(len(first['pending_sources'])):
  rec=pickle.load(st);packed,x,e,loc=pickle.load(st);rec['row']=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc);pending.append(rec)
 assert pickle.load(st)['roundtrips_exact']
with gzip.open('work/3070_Lcurve_univariate_unit_module.binary.gz','rb')as st:
 later=pickle.load(st);assert later['source_descriptors']==descriptors
 for i in range(621):
  packed,x,e,loc=pickle.load(st)
  if i>=len(basis):basis.append(Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc))
pivots=[decpivot(p)for p in later['pivots'][:621]]
for rec in pending:
 row=rec['row']
 for j in range(rec['last'],621):
  co=evaluate(row,pivots[j])
  if co:row=row-co*basis[j];rec['reductions'].append([j,co.encode()])
 rec['row']=row;rec['last']=621
rs=[]
with gzip.open('work/3068_Lcurve_target_residuals.binary.gz','rb')as st:
 head=pickle.load(st);assert head['basis_count']==618
 for i in range(head['target_count']):
  packed,x,e,loc=pickle.load(st);row=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc)
  for j in range(618,621):
   co=evaluate(row,pivots[j])
   if co:row=row-co*basis[j]
  rs.append(row)
 assert pickle.load(st)['roundtrips_exact']
mons=sorted(set(m[:12]for rec in pending for m in rec['row'].p.monoms())|set(m[:12]for r in rs for m in r.p.monoms()));prime=1000000007;xx=3;rd=[]
import random
random.Random(3078).shuffle(pending);random.Random(3079).shuffle(mons)
for rec in pending:
 dd={}
 for m,c in rec['row'].p.to_dict().items():dd[m[:12]]=(dd.get(m[:12],0)+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(xx,int(m[-2]),prime))%prime
 rd.append(dd)
A=nmod_mat([[d.get(m,0)for m in mons]for d in rd],prime);E,rank=A.rref();cols=[];j=0
for i in range(rank):
 while not E[i,j]:j+=1
 cols.append(j);j+=1
E,r2=A.transpose().rref();assert r2==rank;inds=[];j=0
for i in range(rank):
 while not E[i,j]:j+=1
 inds.append(j);j+=1
print('LCURVE_GF_MATRIX_SELECTED',len(basis),len(pending),len(mons),rank,inds,cols,time.monotonic()-start,flush=True)
def integer(p):
 den=fmpz(1)
 for c in p.coeffs():den=den.lcm(c.denominator)
 return p*den,str(den)
ss=[integer(pending[i]['row'].p)for i in inds];tt=[integer(r.p)for r in rs];meta={'scope':'Lcurve eta=xi-1; unitsxi,xi-1,xi-2, prefix621; noD0factorsemantics','rank':int(rank),'row_indices':inds,'compact_monomials':[[int(v)for v in mons[j]]for j in cols],'selected_raw_source_ids':[pending[i]['source']for i in inds],'source_integer_denominators':[d for p,d in ss],'target_integer_denominators':[d for p,d in tt],'source_count':len(sources),'basis_prefix':621,'selected_residual_reductions':[pending[i]['reductions']for i in inds],'selected_residual_units':[[pending[i]['row'].x,pending[i]['row'].e,list(pending[i]['row'].loc)]for i in inds],'target_residual_units':[[r.x,r.e,list(r.loc)]for r in rs]}
with gzip.open('work/3078_Lcurve_small_field_selected.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(meta,st,protocol=5)
 for p,d in ss+tt:pickle.dump(codec.pack_polynomial(p),st,protocol=5)
 pickle.dump({'roundtrips_exact':True},st,protocol=5)
Path('work/3078_Lcurve_small_field_selected.json').write_text(json.dumps(meta,indent=2)+'\n');print('LCURVE_FIELD_INPUT_READY',time.monotonic()-start,flush=True)
