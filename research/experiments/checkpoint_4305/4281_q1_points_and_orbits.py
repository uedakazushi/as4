from pathlib import Path
import json,sys,time
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();prefix='scalar_quarter_two_point_balanced_nondeg_';old=json.load(open('research_inputs/'+prefix+'form_I_xy_one_effective_closed_constructed_AS_open_n_factors.json'));ctx=fmpq_mpoly_ctx.get(('n',));g=fmpq_mpoly('n^6+1',ctx)
for r in old['records']:
 bad=[q['polynomial']for q in r['factors']if not fmpq_mpoly(q['polynomial'],ctx).gcd(g).is_constant()];assert not bad,(r['branch'],bad)
print('ALL_OLD_N_FACTORS_UNIT_AT_Q1',flush=True)
D=json.load(open('research_inputs/'+prefix+'form_I_xy_one_generic_constructed_Koszul.json'));D=json.load(open(D['family_input']));h,s,f,x,y,t=S.symbols('hh v4 v5 x y t');sub={x:1,y:1,t:0};ss=lambda z:S.expand(z).simplify();aux=[S.sympify(z.replace('^','**'))for z in D['auxiliary_numerators']];den=S.sympify(D['auxiliary_denominator'].replace('^','**'));pts=[]
for H,V,F in [(1,(-1+e*2*S.I)/10,j*S.sqrt(3)*(2+e*S.I)/10)for e in [1,-1]for j in [1,-1]]+[(e*S.I,-1/(5+(e*S.I)**3),j*S.sqrt(6)/(2*(5+(e*S.I)**3)))for e in [1,-1]for j in [1,-1]]:
 sv={**sub,h:H,s:V,f:F};uu,v7,v9=[ss(z.subs(sv)/den.subs(sv))for z in aux];v=[S.Integer(0)]*12;v[4]=V;v[5]=F;v[7]=v7;v[9]=v9;v[1]=ss(2*H*((1-2*H)*V+uu));v[3]=ss((1-2*H)*V-2*uu);v[6]=-uu;v[8]=ss(H*uu);v[11]=S.Integer(1)
 for k,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
  co=[S.sympify(z.replace('^','**')).subs(sub)for z in row];v[k]=ss(-sum(co[j]*v[j]for j in range(12)if j!=k)/co[k])
 for q in D['quadrics']:assert ss(S.sympify(q.replace('^','**')).subs(sv))==0
 pts.append([ss(z)for z in v])
Q=json.load(open('research_inputs/'+prefix+'form_I_fifteen_necessary_quadrics.json'));J=json.load(open(Q['parent_six_input']));T=S.Matrix([[S.sympify(z.replace('^','**')).subs(sub)for z in row]for row in J['reflection_T']]);assert T.det()!=0;perm=[]
for v in pts:
 w=[ss(z)for z in T*S.Matrix(v)];assert w[11];w=[ss(z/w[11])for z in w];matches=[k for k,p in enumerate(pts)if all(ss(a-b)==0 for a,b in zip(w,p))];assert len(matches)==1,(w,matches);perm.append(matches[0])
signs=[1,-1,1,-1,-1,1,-1,1,-1,1,1,-1];gp=[]
for v in pts:
 w=[-a*b for a,b in zip(signs,v)];matches=[k for k,p in enumerate(pts)if all(ss(a-b)==0 for a,b in zip(w,p))];assert len(matches)==1;gp.append(matches[0])
orbits=[];left=set(range(8))
while left:
 orb={min(left)}
 while True:
  new=orb|{perm[k]for k in orb}|{gp[k]for k in orb}
  if new==orb:break
  orb=new
 orbits.append(sorted(orb));left-=orb
out={'status':'Q1_EXACT_POINTS_AND_J_G_ORBITS','points':[[str(z)for z in v]for v in pts],'J_permutation':perm,'g_permutation':gp,'orbits':orbits,'seconds':time.monotonic()-st};Path('work/4281_q1_points_and_orbits.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
