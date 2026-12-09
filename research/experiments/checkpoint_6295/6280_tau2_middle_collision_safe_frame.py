from pathlib import Path
import json,time,struct,hashlib
from flint import fmpq,fmpq_poly,nmod_mat
st=time.monotonic();ns={'__name__':'tau2_source_prefix'}
text=Path('work/6230_tau2_nine_membership_matrix.py').read_text();exec(compile(text.split('prime=1000000007')[0],'fresh_tau2_all_source_prefix','exec'),ns)
C,rows=ns['C'],ns['rows'];meta=json.load(open('work/6230_tau2_nine_membership_matrix.json'));fibre=json.load(open('work/6233_tau2_six_univariate_source.json'));old=meta['selected_original_source_indices'];free=list(range(6));dep=[j for j in range(9)if j not in free];nsource=len(old);assert nsource==468
controls=[];skip=[]
for rec in fibre['new_D_K_content_union_factors']:
 f=fmpq_poly(list(map(fmpq,rec['coefficients'])))
 if (f.degree()==1 and -f[0]/f[1]in[0,1,-1,-2,3,4,fmpq(-1,2)]) or f in [fmpq_poly([1,-1,1]),fmpq_poly([3,-2,1]),fmpq_poly([1,0,1])]:skip.append(rec);continue
 found=None
 for prime in [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069,1087,1091]:
  for at in range(2,prime-1):
   if at*(at-1)*(at+1)*(at+2)*(2*at+1)*(at-3)*(at-4)*(at*at-at+1)*(at*at-2*at+3)*(at*at+1)%prime==0:continue
   v=f(at)
   if int(v.numerator)%prime==0 and int(v.denominator)%prime:found=(prime,at);break
  if found:break
 assert found,('NO_FACTOR_ROOT_SELECTOR',rec)
 controls.append({'prime':found[0],'k':found[1],'factor_coefficients':rec['coefficients'],'factor_degree':f.degree()})
assert controls
combinations=[{j:1}for j in old];Vs=[];Bs=[];original_controls=[]
for control in controls:
 prime,at=control['prime'],control['k'];powers=[pow(at,j,prime)for j in range(1+max(e for col in C for dd in col.values()for e in dd))]
 def vec(col):return[sum(c*powers[e]for e,c in col.get(r,{}).items())%prime for r in rows]
 V=nmod_mat([vec(col)for col in C],prime);B=nmod_mat([[V[j,r]for r in range(len(rows))]for j in old],prime);sr=nmod_mat([[V[j,r]for r in range(len(rows))]for j in range(1170)],prime).rank();aug=V.rank();F=nmod_mat([[V[1170+j,r]for r in range(len(rows))]for j in free],prime)
 # Source full rank and chosen freePw quotient basis are necessary for this frame.
 fullchosen=nmod_mat([[V[j,r]for r in range(len(rows))]for j in range(1170)]+[[V[1170+j,r]for r in range(len(rows))]for j in free],prime).rank()
 control.update(full_original_source_rank=sr,all_source_plus_all12Pw_rank=aug,full_source_plus_chosen6Pw_rank=fullchosen,first_basis_source_rank=B.rank())
 if (sr,aug,fullchosen)!=(468,474,474):
  control['true_fibre_or_free_coordinate_rank_change']=True;skip.append(control);print('FINITE_TRUE_RANK_CHANGE_SKIP',control,flush=True);continue
 Vs.append(V);Bs.append(B);original_controls.append(control.copy());print('FINITE_TAU2_FACTOR_ROOT_RANK_CONTROL',control,flush=True)
controls=original_controls
assert controls
changes=[]
for ci,control in enumerate(controls):
 prime=control['prime']
 while Bs[ci].rank()<468:
  B=Bs[ci];Rt,rank=B.transpose().rref();piv=[next(j for j in range(nsource)if Rt[i,j])for i in range(rank)];omit=next(j for j in reversed(range(nsource))if j not in piv)
  R,rank=B.rref();pcols=[next(j for j in range(len(rows))if R[i,j])for i in range(rank)];fcols=[j for j in range(len(rows))if j not in pcols]
  WP=nmod_mat([[Vs[ci][j,p]for p in pcols]for j in range(1170)],prime);RF=nmod_mat([[R[i,f]for f in fcols]for i in range(rank)],prime);WF=nmod_mat([[Vs[ci][j,f]for f in fcols]for j in range(1170)],prime);res=WF-WP*RF
  candidates=[j for j in range(1170)if any(res[j,r]for r in range(len(fcols)))];assert candidates
  add=min(candidates,key=lambda j:(sum(len(dd)for dd in C[j].values()),len(C[j]),j))
  # Constant source-column combination: retain prior good controls, repair this one.
  chosen=None
  for scalar in range(1,len(controls)+3):
   trial=[];ok=True
   for bi,bc in enumerate(controls):
    BB=nmod_mat(Bs[bi]);p=bc['prime']
    for rr in range(len(rows)):BB[omit,rr]=(int(BB[omit,rr])+scalar*int(Vs[bi][add,rr]))%p
    if bi<ci and BB.rank()!=468:ok=False;break
    if bi==ci and BB.rank()<=Bs[bi].rank():ok=False;break
    trial.append(BB)
   if ok:chosen=(scalar,trial);break
  assert chosen,('NO_COMMON_CONSTANT_COLUMN_REPAIR',ci)
  scalar,trial=chosen;combinations[omit][add]=combinations[omit].get(add,0)+scalar;Bs=trial
  changes.append({'control_index':ci,'basis_column_position':omit,'add_original_source_index':add,'integer_scalar':scalar})
  print('FINITE_COMMON_TAU2_COLUMN_REPAIR',changes[-1],'rank',Bs[ci].rank(),'seconds',time.monotonic()-st,flush=True)
 assert all(Bs[j].rank()==468 for j in range(ci+1))
# Choose a square minor at first control; full column ranks checked at ALL controls.
prime=controls[0]['prime'];V=Vs[0];combined_rows=[[Bs[0][j,r]for r in range(len(rows))]for j in range(468)]+[[V[1170+j,r]for r in range(len(rows))]for j in free];R,rank=nmod_mat(combined_rows,prime).rref();assert rank==474;mi=[next(j for j in range(len(rows))if R[i,j])for i in range(rank)];minor=[rows[i]for i in mi]
for j,control in enumerate(controls):
 combined=nmod_mat([[Bs[j][a,r]for r in range(len(rows))]for a in range(468)]+[[Vs[j][1170+a,r]for r in range(len(rows))]for a in free],control['prime']);control['repaired_source_rank']=Bs[j].rank();control['repaired_combined_column_rank']=combined.rank();assert control['repaired_combined_column_rank']==474
newcols=[]
for combination in combinations:
 col={}
 for j,scalar in combination.items():
  for r,dd in C[j].items():
   target=col.setdefault(r,{})
   for e,c in dd.items():target[e]=target.get(e,0)+scalar*c
 col={r:{e:c for e,c in dd.items()if c}for r,dd in col.items()};newcols.append({r:dd for r,dd in col.items()if dd})
selected=newcols+[C[1170+j]for j in free]+[C[1170+j]for j in dep];keys=list(range(4000,4468))+[3000+j for j in free]+[3000+j for j in dep];out=Path('work/6280_tau2_middle_collision_safe_frame.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,474,len(rows),len(dep)));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*len(minor),*minor))
 for col in selected:
  f.write(struct.pack('<I',len(col)))
  for r,dd in sorted(col.items()):
   ts=sorted(dd.items());f.write(struct.pack('<QI',r,len(ts)))
   for e,c in ts:
    ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
report={'status':'FINITE_COMMON_TAU2_SOURCE_COMBINATION_FRAME_AT_ALL_FIRST_DENOMINATOR_FACTOR_ROOT_CONTROLS_ONLY','actual_source_combinations':[[{'original_source_index':j,'integer_coefficient':c}for j,c in sorted(cc.items())]for cc in combinations],'free_Pw_indices':free,'dependent_Pw_indices':dep,'combined_basis_size':474,'all_rows':len(rows),'controls':controls,'skipped_factors_for_separate_parent_or_axis_proof':skip,'column_combination_changes':changes,'minor_rows':minor,'binary_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'binary_bytes':out.stat().st_size,'seconds':time.monotonic()-st,'scope':'Only exact input combinations and finite rank controls. New source columns are CONSTANT INTEGER combinations of original vanishing sources, no freePw assumedzero. RequiresQQ(k)all1422proposals and ALL495integer identities +Pzero, thenchar0gcdcover. Finite roots notproof.'}
Path('work/6280_tau2_middle_collision_safe_frame.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'changes',len(changes),'seconds',report['seconds'],flush=True)
