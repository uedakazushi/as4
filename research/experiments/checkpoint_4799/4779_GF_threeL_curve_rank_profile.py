from pathlib import Path
import json,itertools,functools,sys
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
src=Path('work/4774_actual_three_linear_section_probe.py').read_text().split("inp=json.load")[0];env={'__file__':str(Path('work/4774_actual_three_linear_section_probe.py').resolve())};exec(compile(src,'fresh_actual_B_GF','exec'),env);nc=env['nc'];model=env['model'];images=env['images'];ev=env['ev'];z=nc.constant(0);C=[[z for j in range(12)] for i in range(12)]
for row,(i,j) in enumerate(PAIRS):C[i][j]=sum((ev(s)*images[k] for k,s in enumerate(model['global_kernel_numerator'][row])),z);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return nc.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),z)
P=pf(tuple(range(6)));F=[pf(tuple(range(6))+tail) for tail in itertools.combinations(range(6,12),2)];lines=['ring r=1009,('+','.join('z'+str(i) for i in range(9))+'),dp;','poly P='+str(P)+';','ideal F='+','.join(map(str,F))+';','ideal J;int i;int bad;poly q;']
for j in range(1,13):
 comp=Path('work/4778_GF_curve_component_'+str(j)+'.txt').read_text();lines+=['J='+comp+';','J=std(J);','q=reduce(P,J);','bad=0;for(i=1;i<=15;i++){if(reduce(F[i],J)!=0){bad++;}}','print("COMPONENT='+str(j)+',PZERO="+string(q==0)+",BADBORDER="+string(bad));']
lines+=['quit;'];Path('work/4779_GF_threeL_curve_rank_profile.sing').write_text('\n'.join(lines)+'\n')
