from pathlib import Path
import json,gzip,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mpoly,nmod_mat
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3930_conditional_global_data.json.gz').read_bytes()));C=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));v=C.gens();free=[0,1,3,4,5,6,8,9,11];sel=json.loads(Path('work/3944_compact_global_cost.json').read_text())['selected_Pf_indices'];polys=[fmpq_mpoly(D['source'][45*j],C)//v[0]**2 for j in range(15)]+[fmpq_mpoly(D['source'][675+j],C)for j in sel]+[fmpq_mpoly(D['P'],C)];p=1009;pt=[2,3,7];K=nmod_mpoly_ctx.get(tuple('u'+str(i)for i in range(9)),p);u=K.gens();PP=[];export=[]
for a in polys:
 dd={};out=[]
 for m,c in a.to_dict().items():
  ex=tuple(int(m[i])for i in free);assert sum(ex)==sum(m[:12]);co=int(c.numerator)*pow(int(c.denominator),-1,p)%p
  for k in range(3):co=co*pow(pt[k],int(m[12+k]),p)%p
  dd[ex]=(dd.get(ex,0)+co)%p;out.append([list(ex),[int(m[12+k])for k in range(3)],str(c.numerator),str(c.denominator)])
 PP.append(K.from_dict(dd));export.append(out)
mons=[]
for t in itertools.combinations_with_replacement(range(9),4):
 ee=[0]*9
 for j in t:ee[j]+=1
 mons.append(tuple(ee))
# Smaller affine degree last so free quotient monomials have degree <=3.
mons.sort(key=lambda m:(m[8],m));idx={m:i for i,m in enumerate(mons)};src=[q*u[i]*u[j]for q in PP[:15]for i in range(9)for j in range(i,9)]+PP[15:48]+[PP[-1]*uu for uu in u];ds=[a.to_dict()for a in src];M=nmod_mat([[int(dd.get(m,0))for m in mons]for dd in ds],p);R,rank=M.rref();piv=[next(j for j in range(495)if R[i,j])for i in range(rank)];fr=[j for j in range(495)if j not in piv];print('PZERO_M4_RANK',rank,'FREE',len(fr),'AFFINE_BASIS',[mons[j][:8]for j in fr],flush=True);assert rank==480 and all(mons[j][8]>0 for j in fr)
report={'scope':'GF discovery only; no characteristic-zero dimension assertion','prime':p,'point':pt,'rank':rank,'monomials':[list(m)for m in mons],'free_columns':fr,'basis_affine_exponents':[list(mons[j][:8])for j in fr],'pivot_columns':piv,'polynomials':export,'rref_free_coefficients':[[int(R[i,j])for j in fr]for i in range(rank)],'seconds':time.monotonic()-st};Path('work/3957_Pzero_M4_data.json').write_text(json.dumps(report,separators=(',',':'))+'\n');print('PZERO_M4_EXPORT_DONE',time.monotonic()-st,flush=True)
