from pathlib import Path
p=Path('work/3074_Lcurve_small_field_input.py').read_text();exec(compile(p[:p.index('mons=sorted')],'Lcurve621_load','exec'))
mons=sorted(set(m[:12]for rec in pending for m in rec['row'].p.monoms())|set(m[:12]for r in rs for m in r.p.monoms()));prime=1000000007

def point_rows(xx):
 out=[]
 for rec in pending:
  dd={}
  for m,c in rec['row'].p.to_dict().items():
   assert int(c.denominator)%prime;mon=m[:12];dd[mon]=(dd.get(mon,0)+int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(xx,int(m[-2]),prime))%prime
  out.append([dd.get(m,0)for m in mons])
 return out

def pivots(E,rank):
 j=0;out=[]
 for i in range(rank):
  while not E[i,j]:j+=1
  out.append(j);j+=1
 return out
points=[391346636,285739304];data=[point_rows(xx)for xx in points];inds=[]
for rows in data:
 E,rank=nmod_mat(rows,prime).transpose().rref();assert rank==28;inds.append(pivots(E,rank))
for lam in range(1,58):
 combined=[nmod_mat([[(rows[inds[0][i]][j]+lam*rows[inds[1][i]][j])%prime for j in range(len(mons))]for i in range(28)],prime)for rows in data]
 if all(A.rank()==28 for A in combined):break
else:raise AssertionError('No common full-row-rank constant combination')
cols=[]
for A in combined:
 E,rank=A.rref();cols.append(pivots(E,rank))
for mu in range(1,58):
 square=[nmod_mat([[(int(A[i,cols[0][j]])+mu*int(A[i,cols[1][j]]))%prime for j in range(28)]for i in range(28)],prime)for A in combined]
 if all(A.det()for A in square):break
else:raise AssertionError('No common full-rank coordinate functional combination')
print('PATCHED_MINOR_SELECTED',lam,mu,inds,cols,time.monotonic()-start,flush=True)
ss=[];combinations=[]
for i in range(28):
 a,b=inds[0][i],inds[1][i];p=pending[a]['row'].p+lam*pending[b]['row'].p;den=fmpz(1)
 for c in p.coeffs():den=den.lcm(c.denominator)
 ss.append(p*den);combinations.append({'parts':[{'source':pending[a]['source'],'reductions':pending[a]['reductions'],'units':[pending[a]['row'].x,pending[a]['row'].e,list(pending[a]['row'].loc)],'weight':1},{'source':pending[b]['source'],'reductions':pending[b]['reductions'],'units':[pending[b]['row'].x,pending[b]['row'].e,list(pending[b]['row'].loc)],'weight':lam}],'integer_denominator':str(den)})
tt=[];tden=[]
for r in rs:
 den=fmpz(1)
 for c in r.p.coeffs():den=den.lcm(c.denominator)
 tt.append(r.p*den);tden.append(str(den))
fns=[[[[int(e)for e in mons[cols[0][j]]],1],[[int(e)for e in mons[cols[1][j]]],mu]]for j in range(28)];meta={'scope':'Lcurve621 two-root patched row and coefficient-functional combinations; no new mathematical parameter inverses','rank':28,'source_combinations':combinations,'coordinate_functionals':fns,'target_integer_denominators':tden,'source_count':len(sources),'basis_prefix':621,'selection_points_mod_prime':points,'selection_prime':prime,'lambda':lam,'mu':mu}
with gzip.open('work/3084_Lcurve_patched_field_selected.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(meta,st,protocol=5)
 for p in ss+tt:pickle.dump(codec.pack_polynomial(p),st,protocol=5)
 pickle.dump({'roundtrips_exact':True},st,protocol=5)
Path('work/3084_Lcurve_patched_field_selected.json').write_text(json.dumps(meta,indent=2)+'\n');print('PATCHED_FIELD_INPUT_READY',time.monotonic()-start,flush=True)
