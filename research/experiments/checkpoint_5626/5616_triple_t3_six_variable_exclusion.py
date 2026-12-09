from pathlib import Path
exec(Path('work/5595_triple_cubic_PL_modular_probe.py').read_text().split('mons=sorted')[0])
import math
from flint import fmpz_mat
lit=json.load(open('work/5615_triple_t3_exact_linear_annihilators.json'));forms=[[fmpq(c)for c in row]for row in lit['linear_annihilators']];rows=[]
for row in forms:
 den=math.lcm(*(int(c.denominator)for c in row));rr=[int(c*den)for c in row];g=math.gcd(*rr);rows.append([c//g for c in rr])
print('SHORT_L_LINEAR',fmpz_mat(rows).lll().tolist(),flush=True)
new=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(6)));zz=new.gens();vv=[-sum((forms[i][j+6]*zz[j]for j in range(6)),new.constant(0))for i in range(6)]+list(zz);sub=vv+[new.constant(3)]
def reduced(q):
 q=q.compose(*sub)
 if not q:return q
 den=math.lcm(*(int(c.denominator)for c in q.coeffs()));q*=den;g=math.gcd(*(int(c)for c in q.coeffs()));return q/g
qs=[reduced(q)for q in Q];phis=[reduced(pf(tuple(range(6))+tail))for tail in itertools.combinations(range(6,12),2)];pp=P.compose(*sub);den=math.lcm(*(int(c.denominator)for c in pp.coeffs()));pp*=den;g=math.gcd(*(int(c)for c in pp.coeffs()));pp/=g
src=['ring r=0,('+','.join('z'+str(j)for j in range(6))+'),dp;','poly P='+str(pp)+';','ideal I='+','.join(map(str,qs+phis))+',P-1;','print("START_EXACT_QQ_SIX_VARIABLE_TRIPLE_T3");','ideal G=slimgb(I);','print("EXACT_SIX_VAR_G_SIZE");print(size(G));','print(G);','quit;'];Path('work/5616_triple_t3_six_variable.sing').write_text('\n'.join(src)+'\n');Path('work/5616_triple_t3_six_variable.json').write_text(json.dumps({'status':'EXACT_ORIGINAL_SOURCE_SIX_VARIABLE_REDUCTION_PENDING_UNIT_IDEAL','linear_forms':lit['linear_annihilators'],'variable_images':list(map(str,vv)),'Q':list(map(str,qs)),'Phi':list(map(str,phis)),'P_scaled':str(pp),'P_scale':str(fmpq(den,g))},indent=2)+'\n')
