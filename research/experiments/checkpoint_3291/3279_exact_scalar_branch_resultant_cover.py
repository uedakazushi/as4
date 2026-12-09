from pathlib import Path
import json,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');inp=json.loads(Path('work/3257_exact_frame_pair_resultants.json').read_text());pairs={p['pair']:[fmpq_mpoly(p[k],pc)for k in ['first','second']]for p in inp['pairs']};F,Q=pairs['F_Q'];G,R=pairs['G_R'];new=fmpq_mpoly(json.loads(Path('work/3278_frameC21v9_48_target_0.json').read_text())['nonunit_multiplier_H'],pc);J,rem=divmod(new,F);assert not rem;H30=fmpq_mpoly(json.loads(Path('work/3236_frame_40_target_0.json').read_text())['nonunit_multiplier_H'],pc);H27=fmpq_mpoly(json.loads(Path('work/3244_frame83_39_target_0.json').read_text())['nonunit_multiplier_H'],pc);report=[]
for label,polys in [('F_Q_H30_H27',[F,Q,H30,H27]),('G_R_full_C21_multiplier',[G,R,new])]:
 gcd=None;rs=[]
 for i,j in itertools.combinations(range(len(polys)),2):
  res=polys[i].resultant(polys[j],0);assert res and res.degrees()[0]==0;gcd=res if gcd is None else gcd.gcd(res);gcd=gcd/gcd.leading_coefficient();rs.append({'first':i,'second':j,'resultant_eta':str(res)});print('BRANCH_RESULTANT',label,i,j,'degree',res.total_degree(),'common_gcd_degree',gcd.total_degree(),time.monotonic()-s,flush=True)
  if gcd.total_degree()==0 or (len(gcd)==1 and gcd.degrees()[0]==0):break
 co,fac=gcd.factor();record={'branch':label,'polynomials':[str(p)for p in polys],'pairwise_resultants':rs,'resultant_gcd':str(gcd),'gcd_factors':[[str(p),int(e)]for p,e in fac]};report.append(record);Path('work/3279_exact_scalar_branch_resultant_cover_partial.json').write_text(json.dumps({'status':'EXACT_QQ_BRANCH_RESULTANT_GCD_PARTIAL','branches':report,'seconds':time.monotonic()-s},indent=2)+'\n');print('BRANCH_FINAL_FACTORS',label,[(int(p.total_degree()),int(e),str(p)if p.total_degree()<3 else'')for p,e in fac],time.monotonic()-s,flush=True)
Path('work/3279_exact_scalar_branch_resultant_cover.json').write_text(json.dumps({'status':'EXACT_QQ_BRANCH_RESULTANT_GCD_COVER_DISCOVERY','branches':report,'seconds':time.monotonic()-s},indent=2)+'\n')
