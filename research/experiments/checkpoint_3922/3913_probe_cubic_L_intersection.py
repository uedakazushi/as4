from pathlib import Path
s=Path('work/3891_probe_unconditional_M4_GF.py').read_text();s=s[:s.index('sc=fmpq_mpoly_ctx')]+s[s.index('sc=fmpq_mpoly_ctx'):s.index('source=[a*v[i]*v[j]')];exec(compile(s,'fresh_original_numeric_quadrics','exec'))
def rank_of(polys,degree,nvars=12):
 mons=[]
 for tup in itertools.combinations_with_replacement(range(nvars),degree):
  ee=[0]*nvars
  for j in tup:ee[j]+=1
  mons.append(tuple(ee))
 pos={m:i for i,m in enumerate(mons)};rows=[]
 for pp in polys:
  row=[0]*len(mons)
  for m,c in pp.to_dict().items():row[pos[m[:nvars]]]=int(c.numerator)*pow(int(c.denominator),-1,pr)%pr
  rows.append(row)
 return nmod_mat(rows,pr).rank()
nv=list(v)
for row,pivot in zip(Ls,[0,2,10]):
 dd=row.to_dict();ee=tuple(int(j==pivot)for j in range(12));co=dd[ee];nv[pivot]=-(row-co*v[pivot])/co
for _ in range(3):nv=[p.compose(*nv)for p in nv]
assert all(not L.compose(*nv)for L in Ls)
src=[q*z for q in quad for z in v];triv=[q*L for q in quad for L in Ls];rank=rank_of(src,3);image=rank_of([p.compose(*nv)for p in src],3);tr=rank_of(triv,3);report={'scope':'GF-only structure discovery','I3_rank':rank,'I3_modL_rank':image,'I3_intersect_L_dimension':rank-image,'Q_times_L_dimension':tr,'nontrivial_cubic_L_relations':rank-image-tr,'seconds':time.monotonic()-st};Path('work/3913_cubic_L_intersection.json').write_text(json.dumps(report,indent=2)+'\n');print(report)
