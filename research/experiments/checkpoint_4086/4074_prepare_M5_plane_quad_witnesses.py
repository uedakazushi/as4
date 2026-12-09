from pathlib import Path
import itertools,functools,time,json,struct,math
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
src=Path('work/4071_t_block_original_Pone.py').read_text().split('polys=Q+')[0];exec(compile(src,'fresh_allclosed_block_setup','exec'));start=time.monotonic();p=1009;tv=3
# Universal plane-union quadrics: z_j,alpha -> h^j*p_alpha, h³=1.
pairs=list(itertools.combinations_with_replacement(range(9),2));canonical={};union=[];target_weights=[]
for i,j in pairs:
 key=((i//3+j//3)%3,)+tuple(sorted((i%3,j%3)));mon=u[i]*u[j]
 if key in canonical:union.append(mon-canonical[key]);target_weights.append(key[0])
 else:canonical[key]=mon
assert len(union)==27 and len(canonical)==18
pctx=fmpq_mpoly_ctx.get(('s','f','r','t'));S,Ff,Rr,Tt=pctx.gens();q1=11*S*S+9*Tt*S*Ff+4*S*Rr+fmpq(3,2)*(Tt*Tt+1)*Ff*Ff+fmpq(3,2)*Tt*Ff*Rr+Rr*Rr/2;q2=(21-3*Tt*Tt)*S*S+3*Tt*(Tt*Tt-1)*S*Ff+(3*Tt**4-fmpq(27,2)*Tt*Tt+15)*Ff*Ff+(fmpq(3,2)*Tt**3-6*Tt)*Ff*Rr
for w in range(3):
 for q in [q1,q2]:
  lift=zero
  for ex,c in q.to_dict().items():
   ids=[j for j in range(3)for k in range(int(ex[j]))];assert len(ids)==2;lift+=c*a**int(ex[3])*canonical[(w,)+tuple(ids)]
  union.append(lift);target_weights.append(w)
assert len(union)==33 and all(target_weights.count(w)==11 for w in range(3))

def group(poly):
 scale=1
 for c in poly.to_dict().values():scale=math.lcm(scale,int(c.denominator))
 groups={}
 for ex,c in poly.to_dict().items():
  row=sum(int(ex[j])<<(4*j)for j in range(9));tt=int(ex[9]);co=int(c.numerator)*(scale//int(c.denominator));assert abs(co)<2**63;dd=groups.setdefault(row,{})
  dd[tt]=dd.get(tt,0)+co
 out={}
 for row,dd in groups.items():
  cs=[dd.get(j,0)for j in range(max(dd)+1)]
  while cs and not cs[-1]:cs.pop()
  if cs:out[row]=cs
 return out,scale

bases=[group(q)for q in Q]+[group(pf(ix))for ix in itertools.combinations(range(12),8)];print('M5_BASES_READY',len(bases),time.monotonic()-start,flush=True)
mons3=list(itertools.combinations_with_replacement(range(9),3));sources=[];source_scales=[]
for qi,(dd,sc)in enumerate(bases[:15]):
 for inds in mons3:
  shift=sum(1<<(4*j)for j in inds);sources.append({row+shift:cs for row,cs in dd.items()});source_scales.append(sc)
for dd,sc in bases[15:]:
 for j in range(9):sources.append({row+(1<<(4*j)):cs for row,cs in dd.items()});source_scales.append(sc)
assert len(sources)==6930
targets=[group(P*q)for q in union]
def wt(row):return sum(((row>>(4*j))&15)*(j//3)for j in range(9))%3
def ev(cs):
 z=0
 for c in reversed(cs):z=(z*tv+c)%p
 return z
records=[]
for w in range(3):
 keys=[j for j,dd in enumerate(sources)if dd and{wt(row)for row in dd}=={w}];assert all(len({wt(r)for r in dd})<=1 for dd in sources);rows=sorted({row for j in keys for row in sources[j]});ds=[{r:ev(c)for r,c in sources[j].items()}for j in keys];M=nmod_mat([[d.get(r,0)for d in ds]for r in rows],p);RR,rank=M.rref();cp=[next(j for j in range(len(keys))if RR[i,j])for i in range(rank)];basis=[keys[j]for j in cp];MT=nmod_mat([[ev(sources[j].get(r,[0]))for r in rows]for j in basis],p);RT,rk=MT.rref();assert rk==rank;rp=[next(j for j in range(len(rows))if RT[i,j])for i in range(rank)];br=[rows[i]for i in rp];minor=nmod_mat([[ev(sources[j].get(r,[0]))for j in basis]for r in br],p);det=int(minor.det());assert det;tids=[j for j in range(33)if target_weights[j]==w];rhs=nmod_mat([[ev(targets[j][0].get(r,[0]))for j in tids]for r in br],p);sol=minor.solve(rhs)
 for r in rows:
  for j,tj in enumerate(tids):assert sum(ev(sources[key].get(r,[0]))*int(sol[i,j])for i,key in enumerate(basis))%p==ev(targets[tj][0].get(r,[0]))
 out=Path('work/4074_weight'+str(w)+'_M5_witness.bin');o=out.open('wb');o.write(struct.pack('<IIII',0x41533557,rank,len(rows),len(tids)))
 for j in basis:o.write(struct.pack('<I',j))
 for j in tids:o.write(struct.pack('<I',j))
 for row in br:o.write(struct.pack('<Q',row))
 for dd in [sources[j]for j in basis]+[targets[j][0]for j in tids]:
  o.write(struct.pack('<I',len(dd)))
  for row,cs in dd.items():o.write(struct.pack('<QI',row,len(cs)));o.write(struct.pack('<'+'q'*len(cs),*cs))
 o.close();rec={'weight':w,'rank':rank,'all_rows':len(rows),'source_basis_keys':basis,'target_indices':tids,'target_scales':[targets[j][1]for j in tids],'source_scales':[source_scales[j]for j in basis],'minor_row_keys':br,'minor_determinant':det,'prime':p,'point_t':tv,'binary':str(out)};records.append(rec);print('GF_ONLY_M5_ALL11_TARGET_MEMBERS',w,rank,len(rows),det,time.monotonic()-start,flush=True)
rep={'scope':'GF witness proposals only, no characteristiczero membership inferred','block_coordinate_determinant':'4','union_quadrics':list(map(str,union)),'quadric_weights':target_weights,'source_count':6930,'records':records,'seconds':time.monotonic()-start};Path('work/4074_M5_plane_quad_witness_bases.json').write_text(json.dumps(rep,indent=2)+'\n')
