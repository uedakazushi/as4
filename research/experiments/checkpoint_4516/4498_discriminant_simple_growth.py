from pathlib import Path
import sys,json,itertools,time,sympy as S
sys.path.insert(0,'code')
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from exact_multivariate_hilbert import hilbert
st=time.monotonic();r,sv,fv,x,y,t=S.symbols('rr v4 v5 x y t');D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));M=json.load(open('work/4496_discriminant_constructed_branches.json'))['simple'];read=lambda z:S.sympify(z.replace('^','**'));mode=sys.argv[1]if len(sys.argv)>1 else'generic';special=lambda z:S.cancel(z.subs(r,2))if mode=='r2'else S.cancel(z);q=[special(read(z))for z in M['quadrics']];fsq=S.factor(S.solve(q[1],fv**2)[0]);elim=S.factor(q[0].subs(fv**2,fsq));pa=S.Poly(elim,sv);A,B,C=[S.factor(pa.nth(j))for j in [2,1,0]];disc=S.factor(B*B-4*A*C);print('S_QUADRATIC',A,B,C,'DISCRIMINANT',disc,flush=True);K=GaussianMultivariateFunctionField(r);F1=NativeQuadraticFunctionField(K,K.from_sympy(disc));ss=(-F1(K.from_sympy(B))+F1.generator)/(2*F1(K.from_sympy(A)))
def eval1(expr):
 return sum((F1(K.from_sympy(co))*ss**int(m[0])for m,co in S.Poly(S.cancel(expr),sv,domain=S.QQ.frac_field(r)).terms()),F1.zero)
f2=eval1(fsq);assert f2;F=NativeQuadraticFunctionField(F1,f2);sval=NativeQuadraticFraction(F,ss,F1.zero);fval=F.generator

def ev(expr):
 return sum((F(K.from_sympy(co))*sval**int(m[0])*fval**int(m[1])for m,co in S.Poly(special(expr),sv,fv,domain=S.QQ.frac_field(r)).terms()),F.zero)
assert all(not ev(qq)for qq in q);V=[ev(read(z))for z in M['coords']];rx=special(r*r+2/r);ry=special(2*r+r**-2);sub={x:rx,y:ry,t:0};CC=[[F.zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 CC[i][j]=sum((F(K.from_sympy(S.cancel(read(c).subs(sub,simultaneous=True))))*V[k]for k,c in enumerate(row)if c!='0'),F.zero);CC[j][i]=-CC[i][j]
print('FRESH_SIMPLE_ORIGINAL_C_READY',time.monotonic()-st,flush=True)
import functools
@functools.cache
def pf(ix):
 if not ix:return F.one
 return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),F.zero)
P=pf(tuple(range(6)));assert P and P.norm().norm();assert all(not pf(tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2));print('PUNIT_BORDER_PF_PASS',time.monotonic()-st,flush=True)
Z,O=F.zero,F.one;ii=F(K.from_sympy(S.I));half=O/2;LL=[[Z]*12 for _ in range(16)]
for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,F(K.from_sympy(rx))),(2,F(K.from_sympy(ry))/2),(8,F(K.from_sympy(ry))/2)]]):
 for row,c in terms:LL[row][col]=c
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=ii;LL[4*j+i][col]=-ii
RR=[[sum((LL[i][j]*CC[j][k]for j in range(12)),Z)for k in range(6)]for i in range(16)];rels=[[(i,j,RR[4*i+j][k])for i in range(4)for j in range(4)if RR[4*i+j][k]]for k in range(6)];HD,rep=hilbert(rels,F,4);report={'status':'EXACT_DISCRIMINANT_SIMPLE_BRANCH_GROWTH','mode':mode,'dimensions':HD,'quotient_reports':rep,'s_quadratic':list(map(str,[A,B,C])),'s_discriminant':str(disc),'f_square':str(fsq),'P_unit_all_four':True,'all_original_border_Pf_zero':True,'seconds':time.monotonic()-st};Path('work/4498_discriminant_simple_growth_'+mode+'.json').write_text(json.dumps(report,indent=2)+'\n');print('DONE',HD,time.monotonic()-st,flush=True)
