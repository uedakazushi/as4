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
rep={'scope':'NonzeroGFminors prove genericQQ(x,y) upper24 andemptyv11boundary; no upperrank inferredfromGFzero','prime':p,'point':point,'M4_minor_rows':rows,'M4_minor_source_columns':cols,'M4_determinant':det,'boundary_minor_columns':bc,'boundary_determinant':bdet,'seconds':time.monotonic()-start};Path('work/4149_tzero_plane_positive_minors.json').write_text(json.dumps(rep,indent=2)+'\n')
lit=json.loads(gzip.decompress(Path(meta['literal_data']).read_bytes()));bad=[];identically=[]
for key in ['sextic_coefficients','coordinate_coefficients','tangent_coefficients']:
 for j,(n,d)in enumerate(lit[key]):
  dd=fmpq_mpoly(d,pc)
  if not ev(dd):bad.append([key,j])
  if not dd.compose(pc.gens()[0],pc.gens()[1],pc.constant(0)):identically.append([key,j])
rep['parent_literal_denominators_zero_at_probe']=bad;rep['parent_literal_denominators_identically_zero_on_t0']=identically;Path('work/4149_tzero_plane_positive_minors.json').write_text(json.dumps(rep,indent=2)+'\n');print('PASS_TZERO_PLANE_UPPER24_BOUNDARY_AND_POLE_DIAGNOSTIC',det,bdet,len(bad),len(identically),time.monotonic()-start,flush=True)
