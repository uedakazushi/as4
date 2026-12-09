exec(open('work/explore596_full_pfaffian_generators.py').read().split("p=pf(tuple(range(6)))")[0])
from flint import nmod_mat
h=s.Symbol('h');RH,*variables=ring(list(symbols)+[h],s.QQ);inputs=[poly.set_ring(RH)for poly in polys]+[variables[-1]*pf(tuple(range(6))).set_ring(RH)-1];grades=[]
for j in indices:
 w=D['weights'][j];grades.append(1 if w==[1,1,1,1]else(1+w.index(2)-w.index(0))%4)
grades.append(1);charge=lambda mon:sum(a*b for a,b in zip(mon,grades))%4
selected=[];parents=[];targetcharge=1
for j,pp in enumerate(inputs):
 for k,mm in enumerate([RH.one]+variables):
  qq=pp*mm;cc={charge(mon)for mon in qq};assert len(cc)==1
  if next(iter(cc))==targetcharge:selected.append(qq);parents.append((j,k))
mons=sorted({mon for pp in selected for mon in pp},key=lambda w:(sum(w),w),reverse=True);mi={mon:j for j,mon in enumerate(mons)};p=1009;rows=[]
for pp in selected:
 row=[0]*len(mons)
 for mon,co in pp.items():row[mi[mon]]=int(co.numerator)%p*pow(int(co.denominator),-1,p)%p
 rows.append(row)
print('MATRIX',len(rows),len(mons),flush=True);mat=nmod_mat(rows,p);echelon,rank=mat.rref();degrees={};low=[]
for j in range(rank):
 first=next(k for k in range(len(mons))if echelon[j,k]);deg=sum(mons[first]);degrees[deg]=degrees.get(deg,0)+1
 if deg<=3:low.append([(mons[k],int(echelon[j,k]))for k in range(len(mons))if echelon[j,k]])
print('RANK',rank,'DEGREES',degrees,'ELAPSED',time.monotonic()-start,flush=True);Path('work/619_macaulay_low.json').write_text(json.dumps({'rank':rank,'degrees':degrees,'relations':low},indent=2)+'\n')
# Obtain independent input rows, to reduce the following rational matrix size.
tr,rr=mat.transpose().rref();pivotrows=[]
for j in range(rr):pivotrows.append(next(k for k in range(len(rows))if tr[j,k]))
Path('work/619_macaulay_input_pivots.json').write_text(json.dumps({'rank':rr,'parents':[parents[k]for k in pivotrows]},indent=2)+'\n');print('INPUT_PIVOTS',rr,flush=True)
