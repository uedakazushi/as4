from pathlib import Path
import json,sympy as S,time
st=time.monotonic();d=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));j=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));n,s,f=S.symbols('n s f');hh,x,y,t,v4,v5=S.symbols('hh x y t v4 v5');sub={hh:1,x:n,y:n,t:0,v4:s,v5:f};read=lambda z:S.sympify(z.replace('^','**'));den=S.factor(read(d['auxiliary_denominator']).subs(sub));nums=[S.factor(read(z).subs(sub)/den)for z in d['auxiliary_numerators']];u,v7,v9=nums;V=[S.Integer(0)]*12;V[4]=s;V[5]=f;V[7]=v7;V[9]=v9;V[1]=2*((n-2)*s+u);V[3]=(n-2)*s-2*u;V[6]=-u;V[8]=u;V[11]=S.Integer(1)
for k,row in zip(d['linear_solved_coordinates'],d['linear_rows']):
 co=[read(z).subs({x:n,y:n,t:0})for z in row];V[k]=S.factor(-sum(co[a]*V[a]for a in range(12)if a!=k)/co[k])
TV=[S.factor(sum(read(z).subs({x:n,y:n,t:0})*V[a]for a,z in enumerate(row)))for row in j['reflection_T']];Q=[S.factor(read(z).subs({hh:1,y:n,t:0,v4:s,v5:f}))for z in d['quadrics']]
print('DEN',den,'Q',Q,flush=True);print('TV4,TV5,TV11',[TV[k]for k in [4,5,11]],flush=True)
G=S.groebner(Q,s,f,domain=S.QQ.frac_field(n));res=[]
for name,target in [('J',V),('minus_g',[-e*V[k]for k,e in enumerate([1,-1,1,-1,-1,1,-1,1,-1,1,1,-1])])]:
 rem=[S.factor(G.reduce(S.together(a-b).as_numer_denom()[0])[1])for a,b in zip(TV,target)];res.append({'name':name,'remainders':[str(v)for v in rem]});print(name,'remainders',rem,flush=True)
P=S.resultant(Q[0],Q[1],f);out={'status':'EXACT_QQ_N_RATIONAL_H1_BRANCH_INVOLUTION_PROBE','denominator':str(den),'quadrics':[str(z)for z in Q],'s_eliminant':str(S.factor(P)),'T_v4_v5_v11':[str(TV[k])for k in [4,5,11]],'fixed_probes':res,'seconds':time.monotonic()-st};Path('work/4465_diagonal_rational_branch_involution.json').write_text(json.dumps(out,indent=2)+'\n')
