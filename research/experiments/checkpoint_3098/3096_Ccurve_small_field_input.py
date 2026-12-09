from pathlib import Path
p=Path('work/3093_raw_Ccurve_unit_module.py').read_text();exec(compile(p[:p.index('pending=[')],'Ccurve_tools','exec'))
from flint import nmod_mat,fmpz
with gzip.open('work/3095_Ccurve_univariate_unit_module.binary.gz','rb')as st:
 head=pickle.load(st);assert head['source_descriptors']==descriptors;allbasis=[]
 for i in range(head['basis_count']):
  packed,x,e,loc=pickle.load(st);allbasis.append(Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc))
 pending=[]
 for i in range(len(head['pending_sources'])):
  rec=pickle.load(st);packed,x,e,loc=pickle.load(st);row=Laurent(codec.unpack_polynomial(packed,ctx),x,e,loc);reds=[]
  for j,q in rec['reductions']:
   if j>=616:row=row+decode(q)*allbasis[j]
   else:reds.append([j,q])
  rec['row']=row;rec['reductions']=reds;rec['last']=min(rec['last'],616);pending.append(rec)
 assert pickle.load(st)['roundtrips_exact']
basis=allbasis[:616];pivots=[decpivot(q)for q in head['pivots'][:616]]
for rec in pending:
 row=rec['row']
 for j in range(rec['last'],616):
  co=evaluate(row,pivots[j])
  if co:row=row-co*basis[j];rec['reductions'].append([j,co.encode()])
 rec['row']=row;rec['last']=616
# Retain all later necessary rows as optional sources, preserving the whole span.
for j in range(616,len(allbasis)):pending.append({'row':allbasis[j],'basis_source':j,'reductions':[],'last':616})
X=g[-2];S=g[11];EE=(2*X-1)*(X+1)/9;P=Laurent(transform_polynomial(nn['SS']));forms=[g[3]-g[5],g[1]-g[10]+(3-X)*g[9]+2*(EE+X)*S,g[4]-g[10]+2*g[9]+(X+EE)*S,g[7]-g[10]-2*g[9]-3*X*S,g[8]-(X-3)*g[9]-(2*EE-3*X)*S,g[9]+(X+1)*S/3];rs=[];target_records=[]
for f in forms:
 row=P*Laurent(f);trace=[]
 for j,pv in enumerate(pivots):
  co=evaluate(row,pv)
  if co:row=row-co*basis[j];trace.append([j,co.encode()])
 rs.append(row);target_records.append({'form':str(f),'reductions':trace,'units':[row.x,row.e,list(row.loc)]})
mons=sorted(set(m[:12]for r in pending for m in r['row'].p.monoms())|set(m[:12]for r in rs for m in r.p.monoms()));prime=1000000007;xx=3;rows=[]
for rec in pending:
 dd={}
 for m,c in rec['row'].p.to_dict().items():dd[m[:12]]=(dd.get(m[:12],0)+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(xx,int(m[-2]),prime))%prime
 rows.append([dd.get(m,0)for m in mons])
A=nmod_mat(rows,prime);E,rank=A.rref();cols=[];j=0
for i in range(rank):
 while not E[i,j]:j+=1
 cols.append(j);j+=1
E,r2=A.transpose().rref();assert r2==rank;inds=[];j=0
for i in range(rank):
 while not E[i,j]:j+=1
 inds.append(j);j+=1
print('CCURVE_FIELD_SELECTION',len(pending),len(mons),rank,inds,cols,time.monotonic()-start,flush=True)
def integral(p):
 den=fmpz(1)
 for c in p.coeffs():den=den.lcm(c.denominator)
 return p*den,str(den)
ss=[integral(pending[i]['row'].p)for i in inds];tt=[integral(r.p)for r in rs];selected=[]
for k,i in enumerate(inds):
 r=pending[i];selected.append({'source':r.get('source'),'basis_source':r.get('basis_source'),'reductions':r['reductions'],'units':[r['row'].x,r['row'].e,list(r['row'].loc)],'integer_denominator':ss[k][1]})
meta={'scope':'Ccurve eta=(2xi-1)(xi+1)/9; unitsxi,2xi-1,xi+1,xi-2 (all3loc REAL); projectionprefix616/fullDAG617','rank':int(rank),'selected_sources':selected,'compact_monomials':[[int(e)for e in mons[j]]for j in cols],'target_integer_denominators':[d for p,d in tt],'target_records':target_records,'basis_prefix':616,'full_necessary_DAG_count':len(allbasis),'source_count':len(sources)}
with gzip.open('work/3096_Ccurve_small_field_selected.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(meta,st,protocol=5)
 for p,d in ss+tt:pickle.dump(codec.pack_polynomial(p),st,protocol=5)
 pickle.dump({'roundtrips_exact':True},st,protocol=5)
Path('work/3096_Ccurve_small_field_selected.json').write_text(json.dumps(meta,indent=2)+'\n');print('CCURVE_FIELD_INPUT_READY',time.monotonic()-start,flush=True)
