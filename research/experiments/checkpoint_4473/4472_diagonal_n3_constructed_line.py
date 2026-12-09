from pathlib import Path
import json,sympy as S,itertools,functools,time
st=time.monotonic();d=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));hh,x,y,t,v4,v5,f=S.symbols('hh x y t v4 v5 f');read=lambda z:S.sympify(z.replace('^','**'));sub={hh:1,x:3,y:3,t:0,v4:S.Rational(1,2),v5:f};den=S.factor(read(d['auxiliary_denominator']).subs(sub));u,v7,v9=[S.factor(read(z).subs(sub)/den)for z in d['auxiliary_numerators']];V=[S.Integer(0)]*12;V[4]=S.Rational(1,2);V[5]=f;V[7]=v7;V[9]=v9;V[1]=2*((3-2)*V[4]+u);V[3]=(3-2)*V[4]-2*u;V[6]=-u;V[8]=u;V[11]=S.Integer(1)
for k,row in zip(d['linear_solved_coordinates'],d['linear_rows']):
 co=[read(z).subs({x:3,y:3,t:0})for z in row];V[k]=S.factor(-sum(co[a]*V[a]for a in range(12)if a!=k)/co[k])
C=[[S.Integer(0)]*12 for _ in range(12)]
for row,(i,j)in zip(d['global_kernel_numerator'],itertools.combinations(range(12),2)):
 C[i][j]=S.expand(sum(read(z).subs({x:3,y:3,t:0})*V[a]for a,z in enumerate(row)));C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return S.Integer(1)
 return S.expand(sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),S.Integer(0)))
P=S.factor(pf(tuple(range(6))));border=[S.factor(pf(tuple(range(6))+tail))for tail in itertools.combinations(range(6,12),2)];g=S.Integer(0)
for z in border:g=S.gcd(g,z)
out={'status':'EXACT_N3_H1_S_HALF_CONSTRUCTED_LINE_ORIGINAL_PFAFFIAN_PROBE','V':[str(z)for z in V],'P':str(P),'all_15_border_Pfaffians':[str(z)for z in border],'gcd':str(g),'all_border_identically_zero':all(z==0 for z in border),'seconds':time.monotonic()-st};Path('work/4472_diagonal_n3_constructed_line.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
