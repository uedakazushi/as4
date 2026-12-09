exec(open('work/explore619_macaulay_degree5.py').read().split('selected=[]')[0])
from itertools import combinations_with_replacement
nonzero=[j for j,idx in enumerate(indices)if D['weights'][idx]!=[1,1,1,1]]+[14];multipliers={d:[RH.one]+variables+[variables[a]*variables[b]for a,b in combinations_with_replacement(range(15),2)]if d==2 else[RH.one]+variables if d==1 else[RH.one]for d in range(3)}
raw=json.loads(Path('work/638_basis.json').read_text());current=[RH.from_dict({tuple(mon):RH.domain.convert(int(co))for mon,co in poly})for poly in raw];history=json.loads(Path('work/638_history.json').read_text())
for iteration in range(2,3):
 output={};ranks=[]
 for targetcharge in range(4):
  selected=[]
  for pp in current:
   degree=max(map(sum,pp));assert degree>=3
   for mm in multipliers[5-degree]:
    qq=pp*mm;cs={charge(mon)for mon in qq};assert len(cs)==1
    if next(iter(cs))==targetcharge:selected.append(qq)
  mons=sorted({mon for pp in selected for mon in pp},key=lambda w:(sum(w),w),reverse=True);mi={mon:j for j,mon in enumerate(mons)};prime=1009;rows=[]
  for pp in selected:
   row=[0]*len(mons)
   for mon,co in pp.items():row[mi[mon]]=int(co.numerator)%prime*pow(int(co.denominator),-1,prime)%prime
   rows.append(row)
  print('ROUND',iteration,'CHARGE',targetcharge,'SHAPE',len(rows),len(mons),flush=True);matrix=nmod_mat(rows,prime);echelon,rank=matrix.rref();ranks.append(rank)
  for j in range(rank):
   terms=[(mons[k],int(echelon[j,k]))for k in range(len(mons))if echelon[j,k]];gcd=tuple(min(mon[k]for mon,co in terms)if k in nonzero else 0 for k in range(15));degree=sum(terms[0][0])-sum(gcd)
   if degree<=4:
    pp=RH.from_dict({tuple(a-b for a,b in zip(mon,gcd)):RH.domain.convert(co)for mon,co in terms});key=tuple(pp.terms());output[key]=pp
  print('RANK',rank,'CURRENT_OUTPUT',len(output),flush=True)
  del matrix,echelon,rows,selected
 current=list(output.values());counts={}
 for pp in current:counts[max(map(sum,pp))]=counts.get(max(map(sum,pp)),0)+1
 history.append({'round':iteration,'ranks':ranks,'basis_count':len(current),'degrees':counts});Path('work/646_history.json').write_text(json.dumps(history,indent=2)+'\n');Path('work/646_basis.json').write_text(json.dumps([[(list(mon),str(co))for mon,co in pp.terms()]for pp in current])+'\n');print('END_ROUND',iteration,len(current),counts,flush=True)
 if min(counts)<3:break
