from pathlib import Path
import json,gzip,time,math,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('k',));K=pc.gen(0);Z=pc.constant(0);one=pc.constant(1);old=json.load(open('work/6075_resonant_double_curve_model.json'));passed=Path('work/6099_kplusone_positive.json');assert json.load(open(passed))['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS';records=[];G=[]
def primitive(p):
 if not p:return p
 D=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=D;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));p/=g
 if p.leading_coefficient()<0:p=-p
 return p
for t in[0,1]:
 path=Path('work/6099_kplusone_positive.target'+str(t)+'.literal.json.gz');s=json.load(gzip.open(path,'rt'));D=fmpq_mpoly(s['common_denominator'],pc);N=[fmpq_mpoly(p,pc)for p in s['cleared_residual_source_numerators']];assert len(N)==293;content=D
 for p in N:
  if p:content=content.gcd(p)
 D=D//content;N=[p//content for p in N];allp=[D]+N;clear=math.lcm(*(int(c.denominator)for p in allp for c in p.to_dict().values()));cg=math.gcd(*(abs(int(c*clear))for p in allp for c in p.to_dict().values()));D=D*clear/cg;N=[p*clear/cg for p in N];assert all(c.denominator==1 for p in[D]+N for c in p.to_dict().values())
 normalized={'target_key':s['target_key'],'common_denominator':str(D),'cleared_residual_source_numerators':list(map(str,N)),'status':'DERIVED_BY_EXACT_COMMON_FACTOR_DIVISION_FROM_NATIVE_ALL494_PASS','original_passed_literal_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'removed_polynomial_common_factor':str(content),'native_all494_report_sha256':hashlib.sha256(passed.read_bytes()).hexdigest()};dest=Path('work/6101_kplusone_target'+str(t)+'_normalized_witness.json.gz')
 with gzip.GzipFile(str(dest),'wb',mtime=0)as f:f.write((json.dumps(normalized,indent=2)+'\n').encode())
 oldD=fmpq_mpoly(old['parent767_two_denominators_specialize_nonzero'][t]['specialized_denominator_nonzero'],pc);g=oldD.gcd(D);assert oldD//g*g==oldD and D//g*g==D;assert (oldD//g).gcd(D//g).total_degree()==0;g=primitive(g);G.append(g);co,fs=g.factor();r={'target_key':s['target_key'],'old_specialized_denominator_degree':int(oldD.degrees()[0]),'new_normalized_denominator_degree':int(D.degrees()[0]),'common_factor_removed_from_new':str(content),'closed_cover_gcd':str(g),'closed_cover_factors':[[str(f),e]for f,e in fs],'old_new_cofactor_gcd_constant':True,'normalized_witness':str(dest)};records.append(r);print('NATIVE_OLD_NEW_CLOSED_COVER_GCD',s['target_key'],str(g),'factors',r['closed_cover_factors'],'seconds',time.monotonic()-start,flush=True)
reflected=pc.from_dict({(int(G[0].degrees()[0])-int(e[0]),):c for e,c in G[0].to_dict().items()});unit=K*(K+1)*(K+2)*(2*K+1)*G[0]*G[1]*reflected;co,fs=unit.factor();unique={str(primitive(f)):primitive(f)for f,e in fs};radical=one
for f in unique.values():radical*=f
radical=primitive(radical);report={'status':'PASS_NATIVE_OLD_NEW_GCD_CLOSED_CONSTRUCTION_LINEAR_COVER_ON_KPLUSONE_CURVE','records':records,'L0_reflected_L1_gcd_reciprocal':str(primitive(reflected)),'all_three_L_cover_unit_radical':str(radical),'all_three_L_cover_unit_factors':list(unique),'proof':'Nativeboth494identitiesnewbasis293normalizedbyEXACTcommonfactordivision. Parent767integeridentitiesspecializeoldDnonzero. Foranyclosedκwithgcd(oldD,newD)nonzeroatleastoneoriginalP*LidentityhasunitD; prefix828Laurentpivotsalso requireκ(κ+1)(κ+2)(2κ+1)unit. L0viaoriginalreflectionκ->1/κ. NoGFupperrankinference. Sourcebinding/negativecontrol6100 requiredbeforeformalpromotion.','scope':'Closedκ ondisplayedunitopen, constructionLnecessityonly; notclosedASexclusion/fullAS4. Freshsourcepermanentwrapper/TeX/PDFstillpending.','seconds':time.monotonic()-start};Path('work/6101_kplusone_closed_originalL_cover.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'unit',str(radical),'seconds',report['seconds'],flush=True)
