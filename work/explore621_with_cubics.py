exec(open('work/explore619_macaulay_degree5.py').read().split('selected=[]')[0])
cubics=json.loads(Path('research_inputs/scalar_quarter_twelve_weight_pfaffian_cubics.json').read_text())
inputs +=[RH.from_expr(s.sympify(rec['polynomial'].replace('^','**'),locals=dict(zip(map(str,symbols),symbols))))for rec in cubics]
from itertools import combinations_with_replacement
quadratic_multipliers=[variables[a]*variables[b]for a,b in combinations_with_replacement(range(15),2)]
nonzero=[j for j,idx in enumerate(indices)if D['weights'][idx]!=[1,1,1,1]]+[14]
reports=[]
for targetcharge in[0,2,3,1]:
 selected=[];parents=[]
 for j,pp in enumerate(inputs):
  for k,mm in enumerate([RH.one]+variables+(quadratic_multipliers if max(map(sum,pp))<=3 else [])):
   qq=pp*mm;cc={charge(mon)for mon in qq};assert len(cc)==1
   if next(iter(cc))==targetcharge:selected.append(qq);parents.append((j,k))
 mons=sorted({mon for pp in selected for mon in pp},key=lambda w:(sum(w),w),reverse=True);mi={mon:j for j,mon in enumerate(mons)};p=1009;rows=[]
 for pp in selected:
  row=[0]*len(mons)
  for mon,co in pp.items():row[mi[mon]]=int(co.numerator)%p*pow(int(co.denominator),-1,p)%p
  rows.append(row)
 print('CHARGE',targetcharge,'MATRIX',len(rows),len(mons),flush=True);mat=nmod_mat(rows,p);echelon,rank=mat.rref();degrees={};interesting=[]
 for j in range(rank):
  terms=[(mons[k],int(echelon[j,k]))for k in range(len(mons))if echelon[j,k]];deg=sum(terms[0][0]);degrees[deg]=degrees.get(deg,0)+1;gcd=tuple(min(mon[k]for mon,co in terms)if k in nonzero else 0 for k in range(15));newdeg=deg-sum(gcd)
  if newdeg<=3:interesting.append({'row':j,'terms':terms,'divisor':gcd,'degree_after_division':newdeg})
 rep={'charge':targetcharge,'rank':rank,'degrees':degrees,'interesting':interesting};reports.append(rep);Path('work/621_localization.json').write_text(json.dumps(reports,indent=2)+'\n');print('RESULT',targetcharge,'RANK',rank,'DEGREES',degrees,'LOCALIZED_LOW',len(interesting),'MINDEG',min([r['degree_after_division']for r in interesting],default=99),flush=True)
