from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');H=lambda p:fmpq_mpoly(json.loads(Path(p).read_text())['nonunit_multiplier_H'],pc)
old=[p/p.leading_coefficient()for p,e in H('work/3200_target_0_flat_identity.json').factor()[1]];new=[p/p.leading_coefficient()for p,e in H('work/3239_two_source_frame_target_0.json').factor()[1]];F,G=sorted(old,key=lambda p:len(p));Q,R=sorted(new,key=lambda p:len(p));reports=[]
for label,a,b in [('F_Q',F,Q),('G_R',G,R)]:
 print('RESULTANT_START',label,flush=True);res=a.resultant(b,0);assert res and res.degrees()[0]==0;print('RESULTANT_DONE',label,'degree_eta',res.degrees()[1],'terms',len(res),'height',max(abs(int(c.numerator)).bit_length()for c in res.coeffs()),time.monotonic()-s,flush=True);co,fac=res.factor();print('RESULTANT_FACTORS',label,[(int(p.total_degree()),int(e))for p,e in fac],time.monotonic()-s,flush=True);reports.append({'pair':label,'first':str(a),'second':str(b),'resultant_in_eta':str(res),'coefficient':str(co),'factors':[[str(p),int(e)]for p,e in fac]})
Path('work/3257_exact_frame_pair_resultants.json').write_text(json.dumps({'status':'EXACT_QQ_PARAMETER_RESULTANTS_NOT_AS_CLASSIFICATION','pairs':reports,'seconds':time.monotonic()-s},indent=2)+'\n')
