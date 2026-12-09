from pathlib import Path
import json,gzip,time,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('k',));s=pc.gen(0);units=[s,s-2,s-4,3*s-16,2*s-3,4*s+3];records=[]
def poly(p):
 d=p.to_dict();return fmpq_poly([d.get((i,),0)for i in range(p.total_degree()+1)])
def textpoly(p):return str(pc.from_dict({(i,):p[i]for i in range(p.degree()+1)if p[i]}))
old=json.load(open('work/7055_fixed_kappa3_denominator_analysis.json'))['records'];newreport=Path('work/7061_alternate_fixed_kappa3_allrows.json');assert json.load(open(newreport))['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
for t in range(3):
 path=Path(f'work/7061_alternate_fixed_kappa3_allrows.target{t}.literal.json.gz');r=json.load(gzip.open(path,'rt'));D=fmpq_mpoly(r['common_denominator'],pc);N=[fmpq_mpoly(x,pc)for x in r['cleared_residual_source_numerators']];g=D
 for n in N:
  if n:g=g.gcd(n)
 D=D//g;N=[n//g for n in N]
 q={'target_key':r['target_key'],'common_denominator':str(D),'cleared_residual_source_numerators':list(map(str,N)),'removed_common_factor':str(g),'source_allrows_literal_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'all294_integer_report_sha256':hashlib.sha256(newreport.read_bytes()).hexdigest(),'scope':'Exact reduced residual rational witness; closed cover certified separately.'}
 dest=Path(f'work/7062_alternate_fixed_kappa3_target{t}_normalized_witness.json.gz')
 with gzip.GzipFile(str(dest),'wb',mtime=0)as f:f.write((json.dumps(q,indent=2)+'\n').encode())
 oldpath=Path(old[t]['normalized_witness']);o=json.load(gzip.open(oldpath,'rt'));oldD=fmpq_mpoly(o['common_denominator'],pc);d=oldD.gcd(D);unknown=d;ex=[]
 for f in units:
  e=0
  while unknown and not unknown%f:unknown//=f;e+=1
  ex.append(e)
 unknown/=unknown.leading_coefficient();a=poly(oldD);b=poly(D);dg,u,v=a.xgcd(b);assert u*a+v*b==dg and textpoly(dg)==str(d)
 # Retain factored Bezout DAG, avoiding huge unnecessary expanded 292-coefficient witnesses.
 bezout={'target_key':r['target_key'],'old_denominator':str(oldD),'new_denominator':str(D),'gcd_monic':str(d),'u':textpoly(u),'v':textpoly(v),'identity':'u*old_denominator+v*new_denominator=gcd_monic','old_normalized_witness':str(oldpath),'new_normalized_witness':str(dest),'scope':'Combining two all-row rational identities gives gcd*T=sum(u*Nold*Cold)+sum(v*Nnew*Cnew). Only invert gcd after six-factor check.'}
 bp=Path(f'work/7062_fixed_kappa3_target{t}_bezout_dag.json.gz')
 with gzip.GzipFile(str(bp),'wb',mtime=0)as f:f.write((json.dumps(bezout,indent=2)+'\n').encode())
 rec={'target_key':r['target_key'],'old_denominator_degree':int(oldD.total_degree()),'new_denominator_degree':int(D.total_degree()),'closed_cover_gcd_monic':str(d),'declared_six_factor_powers_in_gcd':ex,'unknown_gcd_degree_after_removing_only_six_factors':int(unknown.total_degree()),'unknown_gcd':str(unknown),'bezout_integer_rational_polynomial_identity_checked':True,'bezout_u_degree':u.degree(),'bezout_v_degree':v.degree(),'old_witness':str(oldpath),'new_witness':str(dest),'bezout_dag':str(bp)};records.append(rec);print('EXACT_TWO_ACTUAL_FRAME_CLOSED_GCD',rec['target_key'],'degrees',rec['old_denominator_degree'],rec['new_denominator_degree'],'gcd',str(d),'seconds',time.monotonic()-start,flush=True)
q={'status':'PASS_TWO_ACTUAL_SOURCE_FRAME_ALL_CLOSED_SIX_FACTOR_RESIDUAL_MEMBERSHIP_COVER'if all(x['unknown_gcd_degree_after_removing_only_six_factors']==0 for x in records)else'EXACT_TWO_FRAME_GCD_HAS_REMAINING_UNKNOWN_CLOSED_ROOTS','records':records,'only_six_factors_may_be_inverted':True,'original_kappa':3,'serialized_k_equals_original_tau':True,'scope':'Residual allclosed membership only. Must bind actual frames, exact five-pivot replay/column units, and all original global source ancestors before original PL necessity or AS exclusion. No original L or flat6 assumed in this source.','seconds':time.monotonic()-start};Path('work/7062_fixed_kappa3_two_frame_closed_cover.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'],q['seconds'],flush=True)
