from pathlib import Path
import json,time,itertools,math,struct
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,fmpq_mat
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau'));raw=json.load(open('work/6017_quadric_monomial_rows.json'));m2=[tuple(map(int,e))for e in raw['monomials']];m3=sorted({tuple(w.count(i)for i in range(9))for w in itertools.combinations_with_replacement(range(9),3)});wh3={e:i for i,e in enumerate(m3)};A=[[fmpq_mpoly(s,pc)for s in row]for row in raw['source_quadrics_parameter_rows']];cols=[];sizes=[];degrees=[]
for row in A:
 coeff=[c for p in row for c in p.to_dict().values()];D=math.lcm(*(int(c.denominator)for c in coeff));G=math.gcd(*(abs(int(c*D))for c in coeff));row=[p*D/G for p in row]
 for j in range(9):
  col={}
  for e,p in zip(m2,row):
   if p:ex=list(e);ex[j]+=1;col[wh3[tuple(ex)]]=p
  cols.append(col);sizes.append(sum(len(p)for p in col.values()));degrees.append(max(int(p.total_degree())for p in col.values()))
prime=1009;values=[];qq=[]
for col in cols:
 ev={r:int(p(8,9))for r,p in col.items()};qq.append(ev);values.append([ev.get(r,0)%prime for r in range(165)])
source_order=sorted(range(135),key=lambda j:(degrees[j],sizes[j],len(cols[j]),j));REF,rank=nmod_mat([[values[j][r]for j in source_order]for r in range(165)],prime).rref();assert rank==117;ids=[source_order[next(j for j in range(135)if REF[i,j])]for i in range(rank)];candidates=sorted(json.load(open('work/6036_quadric_monomial_order_profiles.json'))['profiles'],key=lambda d:d['score'])[:6];reports=[]
for h,profile in enumerate(candidates):
 priority=profile['variable_priority']
 def key(e):return(sum(e),tuple(-e[j]for j in reversed(priority)))
 order=sorted(range(165),key=lambda j:key(m3[j]),reverse=True);R,rank=nmod_mat([[values[j][r]for r in order]for j in ids],prime).rref();assert rank==117;piv=[order[next(j for j in range(165)if R[i,j])]for i in range(rank)];free=[r for r in range(165)if r not in piv];assert len(free)==48
 # Recover the degree2 leading monomials in the same order at the control point.
 o2=sorted(range(45),key=lambda j:key(m2[j]),reverse=True);v2=[[int(p(8,9).numerator)%prime*pow(int(p(8,9).denominator)%prime,-1,prime)%prime for p in row]for row in A];RR,r2=nmod_mat([[row[j]for j in o2]for row in v2],prime).rref();assert r2==15;lm2=[m2[o2[next(j for j in range(45)if RR[i,j])]]for i in range(15)];new=[i for i,r in enumerate(piv)if not any(all(a<=b for a,b in zip(l,m3[r]))for l in lm2)];assert len(new)==22
 MM=nmod_mat([[values[j][r]for r in piv]for j in ids],prime);BB=nmod_mat([[values[j][r]for r in free]for j in ids],prime);W=MM.solve(BB);subset=[]
 for i in new:
  nonzero=[q for q in range(48)if W[i,q]]
  assert nonzero
  for at in[0,24,47]:
   q=min(nonzero,key=lambda q:abs(q-at));index=117*q+i
   if index not in subset:subset.append(index)
 prefix=Path('work/6044_cubic_order_'+str(h));path=prefix.with_suffix('.bin')
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x41533447,117,117,48));f.write(struct.pack('<'+'I'*165,*(list(range(117))+list(range(2000,2048)))));f.write(struct.pack('<'+'Q'*117,*range(117)))
  for r in piv+free:
   entries={i:cols[j][r]for i,j in enumerate(ids)if r in cols[j]};f.write(struct.pack('<I',len(entries)))
   for i,p in sorted(entries.items()):
    terms=p.to_dict();f.write(struct.pack('<QI',i,len(terms)))
    for (a,b),c in sorted(terms.items()):assert c.denominator==1;s=str(int(c)).encode();f.write(struct.pack('<II',int(a)|(int(b)<<8),len(s)));f.write(s)
 indices=Path(str(prefix)+'_indices.txt');indices.write_text('\n'.join(map(str,subset))+'\n')
 gg=[math.gcd(*qq[j].values())for j in ids];QA=fmpq_mat([[qq[j].get(r,0)//g for r in piv]for j,g in zip(ids,gg)]);QB=fmpq_mat([[qq[j].get(r,0)//g for r in free]for j,g in zip(ids,gg)]);QW=QA.solve(QB);assert fmpq_mat([[qq[j].get(r,0)for r in piv]for j in range(135)])*QW==fmpq_mat([[qq[j].get(r,0)for r in free]for j in range(135)])
 rec={'profile_index':h,'variable_priority':priority,'G2_score':profile['score'],'source_Q_linear_indices':ids,'pivot_monomial_indices':piv,'free_monomial_indices':free,'new_cubic_leading_positions':new,'sampled_output_indices':subset,'QQ_point_all135_sources_transposition_checked':True,'input_path':str(path),'indices_path':str(indices)};reports.append(rec);print('CUBIC_ORDER_INPUT_READY',h,priority,'outputs',len(subset),'seconds',time.monotonic()-st,flush=True)
Path('work/6044_cubic_order_profile_inputs.json').write_text(json.dumps({'status':'CUBIC117_TRANSPOSE_POINT_CONTROLS_ONLY_NOT_GENERIC_PROOF','records':reports,'monomials_degree3':m3,'seconds':time.monotonic()-st},indent=2)+'\n')
