from pathlib import Path
import json,gzip,itertools,time,functools
from flint import nmod_mat,nmod_poly,fmpq_mpoly,fmpq_mpoly_ctx
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_global_split_linear_kernel.py').read_text();s=s[:s.index('# v4 is')];s=s.replace("point=inp['point']","point=[2,3,0]");exec(compile(s,'fresh_t_axis_conditional_GF','exec'));start=time.monotonic();meta=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_three_linear_generic_exhaustion.json').read_text());selected=list(range(495));source=[q*u[i]*u[j]for q in Q for i in range(9)for j in range(i,9)]+[Pf[j]for j in selected];mons=[]
for tt in itertools.combinations_with_replacement(range(9),4):
 ex=[0]*9
 for j in tt:ex[j]+=1
 mons.append(tuple(ex))
ds=[a.to_dict()for a in source];M=nmod_mat([[int(d.get(e,0))for d in ds]for e in mons],p);RR,rank=M.rref();print('T_ZERO_PLANE_FULL_M4_RANK',rank,flush=True);assert rank==471;cols=[next(j for j in range(len(ds))if RR[i,j])for i in range(rank)];MT=nmod_mat([[int(ds[j].get(e,0))for e in mons]for j in cols],p);RT,rt=MT.rref();rows=[next(j for j in range(495)if RT[i,j])for i in range(rt)];det=int(nmod_mat([[int(ds[j].get(mons[i],0))for j in cols]for i in rows],p).det());assert det
bu=list(u);bu[8]=zero;bQ=[q.compose(*bu)for q in Q];bPf=[Pf[j].compose(*bu)for j in selected];bs=[q*u[i]*u[j]for q in bQ for i in range(8)for j in range(i,8)]+bPf;bm=[]
for tt in itertools.combinations_with_replacement(range(8),4):
 ex=[0]*9
 for j in tt:ex[j]+=1
 bm.append(tuple(ex))
bd=[q.to_dict()for q in bs];MB=nmod_mat([[int(d.get(e,0))for d in bd]for e in bm],p);RB,rk=MB.rref();print('T_ZERO_PLANE_BOUNDARY_RANK',rk,flush=True);assert rk==330;bc=[next(j for j in range(len(bs))if RB[i,j])for i in range(rk)];bdet=int(nmod_mat([[int(bd[j].get(e,0))for j in bc]for e in bm],p).det());assert bdet
lit=json.loads(gzip.decompress(Path(meta['literal_data']).read_bytes()));vals=[]
for key in ['sextic_coefficients','coordinate_coefficients','tangent_coefficients']:
 for n,d in lit[key]:
  nn=fmpq_mpoly(n,pc);dd=fmpq_mpoly(d,pc);assert ev(dd);vals.append(ev(nn)*pow(ev(dd),-1,p)%p)
f6=nmod_poly(vals[:6]+[1],p);aa=[nmod_poly(vals[6+6*i:12+6*i],p)for i in range(8)];tt=[nmod_poly(vals[54+6*i:60+6*i],p)for i in range(8)];coeff=[row[:]for row in D['global_kernel_numerator']];Cnew=[[nmod_poly([],p)]*12 for _ in range(12)];BB=B
for row,(i,j)in zip(coeff,itertools.combinations(range(12),2)):
 cc=[sum((ev(fmpq_mpoly(row[k],pc))*ev(BB[k][l])for k in range(12)),0)%p for l in range(9)];zz=sum((c*q for c,q in zip(cc,aa+[nmod_poly([1],p)])),nmod_poly([],p))%f6;Cnew[i][j]=zz;Cnew[j][i]=-zz
R=meta['rank_four_pivot'];Norm=nmod_mat(24,24,p)
for i in range(4):
 for j in range(4):
  for k in range(6):
   z=Cnew[R[i]][R[j]]*nmod_poly([0]*k+[1],p)%f6
   for l in range(6):Norm[6*i+l,6*j+k]=int(z[l])
ndet=int(Norm.det());assert ndet
@functools.cache
def dm(e):
 a,b=nmod_poly([1],p),nmod_poly([],p)
 for i,n in enumerate(e):
  for j in range(n):a,b=a*aa[i]%f6,(a*tt[i]+b*aa[i])%f6
 return a,b
ib=meta['image_basis_exponents'];im=[]
for e in ib:
 z=dm(tuple(e));im.append([int(z[i][j])for i in range(2)for j in range(6)])
idet=int(nmod_mat([[im[j][i]for j in range(12)]for i in range(12)],p).det());assert idet;rep={'scope':'PositiveGFminors only, prove nonzero genericQQ(x,y) determinants; literal663identities can be specialized since allcoefficientdenoms nonzero att0','prime':p,'point':point,'M4_minor_rows':rows,'M4_minor_source_columns':cols,'M4_determinant':det,'boundary_minor_columns':bc,'boundary_determinant':bdet,'rank4_norm_determinant':ndet,'image_determinant':idet,'seconds':time.monotonic()-start};Path('work/4147_tzero_plane_positive_minors.json').write_text(json.dumps(rep,indent=2)+'\n');print('PASS_T_ZERO_PLANE_UPPER24_AND_QUOTIENT12_POSITIVE_MINORS',det,bdet,ndet,idet,time.monotonic()-start,flush=True)
