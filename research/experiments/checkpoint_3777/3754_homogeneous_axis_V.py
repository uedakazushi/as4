from pathlib import Path
import json,sympy as S
D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));h,s,f,r=S.symbols('hh v4 v5 rr');x=1/h-h*h;y,t=S.symbols('y t');sub={S.Symbol('hh'):h,S.Symbol('v4'):s,S.Symbol('v5'):f,S.Symbol('x'):x,y:0,t:0};den=S.cancel(S.sympify(D['auxiliary_denominator']).subs(sub));uu,g,j=[S.cancel(S.sympify(q).subs(sub)/den)for q in D['auxiliary_numerators']];V=[S.Integer(0)]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[1]=2*h*(-2*h*s+uu);V[3]=-2*h*s-2*uu;V[6]=-uu;V[8]=h*uu;V[11]=1
for jj,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 cs=[S.sympify(q).subs({S.Symbol('x'):x,y:0,t:0})for q in row];V[jj]=S.cancel(-sum(cs[k]*V[k]for k in range(12)if k!=jj)/cs[jj])
rows=[]
for v in V:
 p=S.Poly(v,s,f,domain=S.QQ.frac_field(h));assert p.total_degree()<=1;rows.append([str(S.cancel(p.coeff_monomial(m)))for m in[s,f,1]])
q=[]
for z in D['quadrics']:
 ex=S.sympify(z).subs({S.Symbol('hh'):h,y:0,t:0});P=S.Poly(ex,s,f);q.append(str(S.expand(sum(co*s**m[0]*f**m[1]*r**(2-sum(m))for m,co in P.terms()))))
R={'status':'EXACT_HOMOGENEOUS_LINEAR_TOP_COORDINATES_AND_CONICS','variables':['hh','v4','v5','rr'],'x':'1/hh-hh²','V_linear_coefficient_order':['s','f','r'],'V':rows,'quadrics':q};Path('work/3754_homogeneous_axis_V.json').write_text(json.dumps(R,indent=2)+'\n');print('HOMOGENEOUS_V_LINEAR_ALL12_PASS','auxden',den,flush=True)
