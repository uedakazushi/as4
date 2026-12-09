from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');d=json.loads(Path('work/3279_exact_scalar_branch_resultant_cover.json').read_text());r=d['branches'][1];G=fmpq_mpoly(r['polynomials'][0],pc);gcd=fmpq_mpoly(r['resultant_gcd'],pc);records=[]
for path in ['work/3236_frame_40_target_0.json']:
 h=fmpq_mpoly(json.loads(Path(path).read_text())['nonunit_multiplier_H'],pc);res=G.resultant(h,0);assert res and res.degrees()[0]==0;gcd=gcd.gcd(res);gcd=gcd/gcd.leading_coefficient();records.append({'frame_path':path,'H':str(h),'resultant_G_H_eta':str(res)});print('EXTENDED_G_BRANCH',path,'gcddegree',gcd.total_degree(),'factors',[(int(p.total_degree()),int(e),str(p)if p.total_degree()<3 else'')for p,e in gcd.factor()[1]],time.monotonic()-s,flush=True)
Path('work/3281_extended_G_branch_resultants.json').write_text(json.dumps({'status':'EXACT_QQ_EXTENDED_G_BRANCH_RESULTANTS_DISCOVERY','records':records,'resultant_gcd':str(gcd),'factors':[[str(p),int(e)]for p,e in gcd.factor()[1]],'seconds':time.monotonic()-s},indent=2)+'\n')
