from pathlib import Path
exec(Path('work/5727_double_tau_restricted_GB_proposal.py').read_text())
from flint import nmod_mat
prime=1009;at=9;plane=json.load(open('work/5730_double_r2_simple_plane.json'))['matrix'];linear=[]
for j in range(12):
 if j in [4,5,11]:continue
 den=one
 for v in plane[j]:den=(den//den.gcd(poly(v['d'])))*poly(v['d'])
 L=den*images[j]-sum((poly(v['n'])*(den//poly(v['d']))*images[k]for v,k in zip(plane[j],[4,5,11])),z)
 if L:linear.append(L)
rr=[fmpq_mpoly(p.replace('**','^'),cx)for p in rr];sources=[q*ws[i]*ws[j]for q in rr[:15]for i in range(7)for j in range(i,7)]+rr[15:30];targets=[rr[-1]*v for v in linear];mons=sorted({tuple(w.count(i)for i in range(7))for w in itertools.combinations_with_replacement(range(7),4)});wh={ex:i for i,ex in enumerate(mons)}
def vector(p):
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(wh[ex[:7]],{})[ex[7]]=c
 return {i:fmpq_poly([ds.get(j,0)for j in range(max(ds)+1)])for i,ds in dd.items()}
from flint import fmpq_poly
sv=[vector(p)for p in sources];bv=[vector(p)for p in targets]
def mod(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
def mat(vs):return nmod_mat([[mod(p.get(i,fmpq_poly([]))(at))for i in range(210)]for p in vs],prime)
A=mat(sv);B=mat(bv);R,rank=A.rref();monrows=[next(j for j in range(210)if R[i,j])for i in range(rank)];RT,rt=A.transpose().rref();cols=[next(j for j in range(435)if RT[i,j])for i in range(rt)];BR,br=B.transpose().rref();bis=[next(j for j in range(len(bv))if BR[i,j])for i in range(br)];assert rank==rt==194 and br==4
bsel=[bv[i]for i in bis];lines=[linear[i]for i in bis];entries=[]
for a,i in enumerate(monrows):
 ps=[sv[j].get(i,fmpq_poly([]))for j in cols]+[v.get(i,fmpq_poly([]))for v in bsel];den=math.lcm(*(int(c.denominator)for p in ps for c in p.coeffs()))
 for b,p in enumerate(ps):
  if p:entries.append((a,b,[str(int(c*den))for c in p.coeffs()]))
with open('work/5733_double_tau_small_matrix.txt','w')as f:
 f.write(f'{rank} 4 {len(entries)}\n')
 for a,b,cs in entries:f.write(f'{a} {b} {len(cs)} '+' '.join(cs)+'\n')
out={'status':'EXACT_SMALL_SOURCE_READY_SELECTION_ONLY_GF','selected_columns':cols,'selected_monomial_rows':monrows,'selected_target_indices':bis,'linear_targets':[str(p)for p in lines],'source_count':len(sources),'matrix_rank_proposal':rank,'source_term_counts':[len(p)for p in sources],'target_term_counts':[len(rr[-1]*p)for p in lines],'seconds':time.monotonic()-st};Path('work/5733_double_tau_small_selection.json').write_text(json.dumps(out,indent=2)+'\n');print('SMALL_MATRIX_READY',rank,len(entries),time.monotonic()-st,flush=True)
