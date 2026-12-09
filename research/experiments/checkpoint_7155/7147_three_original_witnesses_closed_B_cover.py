from pathlib import Path
import json,gzip,time,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('k',));s=pc.gen(0);units=[s,s-2,s-4,3*s-16,2*s-3,4*s+3];prefixes=[f'work/714{4+j}_original1203_B_witness{j}_allrows'for j in range(3)];records=[]
for p in prefixes:assert json.load(open(p+'.json'))['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
def dense(p):
 d=p.to_dict();return fmpq_poly([d.get((i,),0)for i in range(p.total_degree()+1)])
def textpoly(p):return str(pc.from_dict({(i,):p[i]for i in range(p.degree()+1)if p[i]}))
def save(path,r):
 with gzip.GzipFile(path,'wb',mtime=0)as f:f.write((json.dumps(r,indent=2)+'\n').encode())
for t in range(3):
 Ds=[];paths=[]
 for j,prefix in enumerate(prefixes):
  p=Path(prefix+f'.target{t}.literal.json.gz');lit=json.load(gzip.open(p,'rt'));assert lit['target_key']==8000+t;D=fmpq_mpoly(lit['common_denominator'],pc);N=[fmpq_mpoly(x,pc)for x in lit['cleared_residual_source_numerators']];assert len(N)==1203;g=D
  for n in N:
   if n:g=g.gcd(n)
  oldD=D;D=D//g;newN=[n//g for n in N];assert D*g==oldD and all(a*g==b for a,b in zip(newN,N));Ds.append(D);dest=f'work/7147_original_B_target{t}_witness{j}_normalized.json.gz';save(dest,{'target_key':8000+t,'common_denominator':str(D),'cleared_original_source_numerators':list(map(str,newN)),'exact_common_factor_removed':str(g),'all495_positive_report_sha256':hashlib.sha256(Path(prefix+'.json').read_bytes()).hexdigest(),'literal_sha256':hashlib.sha256(p.read_bytes()).hexdigest()});paths.append(dest)
 g=Ds[0];steps=[]
 for j in range(1,3):
  oldg=g;g=oldg.gcd(Ds[j]);gg,u,v=dense(oldg).xgcd(dense(Ds[j]));assert u*dense(oldg)+v*dense(Ds[j])==gg and textpoly(gg)==str(g);steps.append({'previous_gcd':str(oldg),'next_actual_denominator':str(Ds[j]),'next_gcd':str(g),'u':textpoly(u),'v':textpoly(v),'exact_Bezout_polynomial_identity_checked':True})
 unknown=g;powers=[]
 for f in units:
  e=0
  while unknown and not unknown%f:unknown//=f;e+=1
  powers.append(e)
 unknown/=unknown.leading_coefficient();dag=f'work/7147_original_B_target{t}_three_witness_Bezout_DAG.json.gz';save(dag,{'target_key':8000+t,'normalized_original_witnesses':paths,'actual_denominators':list(map(str,Ds)),'Bezout_steps':steps,'final_gcd_monic':str(g),'proof':'EachinputidentitywascheckedonALL1203originalsources/ALL495wordrows. Iterativelymultiplypassedidentitiesbyu/vandadd toobtain gcd*PB=sumoriginalsourcecoefs. DivideonlyafterdeclaredS6unitcheck.'});rec={'target_key':8000+t,'actual_original_denominator_degrees':[int(p.total_degree())for p in Ds],'final_original_closed_cover_gcd':str(g),'known_six_factor_powers':powers,'remaining_unknown_degree':int(unknown.total_degree()),'original_source_count':1203,'all_original_word_rows_per_witness':495,'Bezout_DAG':dag};records.append(rec);print('THREE_ACTUAL_ORIGINAL_B_WITNESSES_CLOSED_GCD',rec['target_key'],'degrees',rec['actual_original_denominator_degrees'],'gcd',str(g),'seconds',time.monotonic()-start,flush=True)
r={'status':'PASS_ALL_CLOSED_ORIGINAL_KAPPA3_CONDITIONAL_PB_NECESSITY_ON_DECLARED_SIX_FACTOR_OPEN'if all(x['remaining_unknown_degree']==0 for x in records)else'UNRESOLVED_ORIGINAL_PB_CLOSED_COEFFICIENTS_REMAIN','records':records,'no_original_B_or_flat_six_assumed':True,'original_L_three_conditions_assumed_for_this_source_only':True,'only_declared_six_factors_and_QQ_constants_inverted':True,'scope':'OriginalLnecessityseparately7100+originalsourcebinding. ThenoriginalPunit=>B=0 andfullG6kernelbyunitpivots. ASexclusionrequiresparent785allclosedflat6+otherexcludedcoefficientparents+Tzero750. Formalpromotion/PDFupdatepending.','seconds':time.monotonic()-start};Path('work/7147_original_kappa3_three_witness_closed_B_cover.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
