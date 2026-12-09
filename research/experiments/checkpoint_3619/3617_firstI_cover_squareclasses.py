import sympy as S,json
from pathlib import Path
y,s,f=S.symbols('y s f');A=y**5-3*y**4-18*y**3+78*y**2-107*y+89;B=12*y**2-44*y+40;C=5-3*y;disc=S.factor(B*B-4*A*C);rat=(7-y)/(3*y-5)
print('A',S.factor(A),'B',S.factor(B),'DISC',disc,'R',rat,'D*R',S.factor(disc*rat),flush=True)
# Compare original two equations with triangular description, with explicit scalars.
D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));h,t,v4,v5=S.symbols('hh t v4 v5');qs=[S.sympify(q).subs({h:1,t:0,v4:s,v5:f}).expand()for q in D['quadrics']];tri=[A*s*s+B*s+C,(3*y-5)*f*f+(y-7)*s*s]
for q in qs:
 print('qfactor',S.factor(q),flush=True)
 # polynomial span in [s²,s,f²,1], solve scalar combination
 c1,c2=S.symbols('c1 c2');eq=S.Poly(q-c1*tri[0]-c2*tri[1],s,f);ans=S.solve(eq.coeffs(),[c1,c2]);print('span',ans,flush=True)
Path('work/3617_cover_squareclasses.json').write_text(json.dumps({'A':str(A),'B':str(B),'C':str(C),'discriminant':str(disc),'second_squareclass':str(rat),'product':str(S.factor(disc*rat))},indent=2)+'\n')
