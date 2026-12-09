import runpy,json,sys,time
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_cas import replay
setup=Path('work/2295_balanced_nondeg_tone_degree_five_span.py').read_text().split('P=conv(native')[0];exec(compile(setup,'work/2295_setup','exec'));P=conv(native['SS']);record=json.load(open('work/2299_balanced_nondeg_tone_character_zero_direct.json'));rels=record['records'][0]['quadratic_relations'];PF=[conv(q)for ix,q in native['sources']if ix[:6]==tuple(range(6))];assert len(PF)==15
print('SS_FACTOR',s.factor(P.as_expr()),flush=True)
strpoly=lambda p:str(p).replace('**','^')
import re
fix=lambda txt:re.sub(r'(\w+)\^(\d+)',r'(\1^\2)',txt)
lines=['ring r=0,('+','.join('v'+str(j)for j in range(12))+',h),dp;','poly P='+fix(strpoly(P))+';','ideal ORIGINAL='+','.join(fix(strpoly(q))for q in PF)+',h*(4*P)-1;','ideal NECESSARY='+','.join(fix(strpoly(q))for q in rels)+';','ideal G=std(ORIGINAL+NECESSARY);','ideal RED=reduce(ORIGINAL,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("source");}}','print("TONE_CHAR0_G_BEGIN");print(G);print("TONE_CHAR0_G_END");print("DIMENSION");print(dim(G));print("TONE_CHAR0_STRICT_QQ_PASS");quit;'];src='\n'.join(lines)+'\n';Path('work/2302_balanced_nondeg_tone_char0.sing').write_text(src)
try:
 out=replay(src,'balanced_nondeg_tone_char0_eliminate','scalar_quarter_Kronecker_samples_discovery','TONE_CHAR0_STRICT_QQ_PASS',timeout=35,return_stdout=True);print(out['stdout'],flush=True)
except Exception as e:out={'status':'UNRESOLVED','reason':type(e).__name__+':'+str(e)[-4000:]};print(out,flush=True)
Path('work/2302_balanced_nondeg_tone_char0.json').write_text(json.dumps(out,indent=2)+'\n')
