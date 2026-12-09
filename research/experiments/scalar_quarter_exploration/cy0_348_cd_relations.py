import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
a,b,c,d=Y;z=s.symbols('xi:7');p,q,r=s.symbols('p q r')
for name,sub in [('fat_free_cd_square_axis',{z[1]:0,z[5]:0,z[6]:1,z[0]:-p*q,z[2]:p,z[3]:q,z[4]:r}),('fat_free_cd_nonsquare_axis',{z[0]:0,z[4]:0,z[2]:z[5]/2}),('fat_free_cd_nonsquare_other',{z[3]:0,z[5]:0})]:
 j=json.loads(Path('work/348_'+name+'_pf.json').read_text());Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in j['U']],*K);F=(Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(j['Cr'])).subs(sub,simultaneous=True).applyfunc(s.expand);print('MODEL',name,flush=True)
 for k in range(11):print('COL',k,[(i,s.factor(v))for i,v in enumerate(F[:,k])if v],flush=True)
 Path('work/348_'+name+'_reduced_F.json').write_text(json.dumps({'F':[[str(v)for v in row]for row in F.tolist()]},indent=2)+'\n')
