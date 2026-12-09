from pathlib import Path
import sys,json,itertools,functools,time,sympy as S
sys.path.insert(0,'code');from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
st=time.monotonic();r,k,sv,fv,x,y,t=S.symbols('rr kk v4 v5 x y t');D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));M=json.load(open('work/4496_discriminant_constructed_branches.json'))['simple'];R=json.load(open('work/4500_discriminant_simple_rationalization.json'));read=lambda z:S.sympify(z.replace('^','**'));ss=read(R['s']);ff=S.factor(k**8*(k**6+2*k**3-1)/S.denom(ss));assert S.cancel(ff*ff-read(R['f_square']))==0;Vsp=[S.factor(read(z).subs({r:k*k,sv:ss,fv:ff},simultaneous=True))for z in M['coords']];K=GaussianMultivariateFunctionField(k);V=list(map(K.from_sympy,Vsp));rx=k**4+2/k**2;ry=2*k*k+k**-4;sub={x:rx,y:ry,t:0};CC=[[K.zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 CC[i][j]=sum((K.from_sympy(S.cancel(read(c).subs(sub,simultaneous=True)))*V[jj]for jj,c in enumerate(row)if c!='0'),K.zero);CC[j][i]=-CC[i][j]
print('RATIONAL_ORIGINAL_C_READY',time.monotonic()-st,flush=True)
@functools.cache
def pf(ix):
 if not ix:return K.one
 return sum(((-1 if j%2==0 else 1)*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
P=pf(tuple(range(6)));assert P;assert all(not pf(tuple(range(6))+tail)for tail in itertools.combinations(range(6,12),2));print('RATIONAL_ORIGINAL_PUNIT_PF_PASS',time.monotonic()-st,flush=True)
Z,O=K.zero,K.one;ii=K.from_sympy(S.I);half=O/2;LL=[[Z]*12 for _ in range(16)]
for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-O)],[(11,half),(14,half)],[(15,O),(2,-half),(8,-half)],[(5,O),(10,O),(0,K.from_sympy(rx)),(2,K.from_sympy(ry)/2),(8,K.from_sympy(ry)/2)]]):
 for row,c in terms:LL[row][col]=c
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):LL[4*i+j][col]=ii;LL[4*j+i][col]=-ii
RR=[[sum((LL[i][j]*CC[j][ell]for j in range(12)),Z)for ell in range(6)]for i in range(16)];rels=[[(i,j,RR[4*i+j][ell])for i in range(4)for j in range(4)if RR[4*i+j][ell]]for ell in range(6)];HD,rep=hilbert(rels,K,4);report={'status':'PASS_EXACT_DISCRIMINANT_RATIONAL_SIMPLE_BRANCH_GROWTH','parameter':'rr=kk²','dimensions':HD,'quotient_reports':rep,'s':str(ss),'f':str(ff),'original_coordinates':list(map(str,Vsp)),'P':str(S.factor(K.to_sympy(P))),'all_original_border_Pf_zero':True,'seconds':time.monotonic()-st};Path('work/4501_discriminant_rational_growth.json').write_text(json.dumps(report,indent=2)+'\n');print('DONE',HD,time.monotonic()-st,flush=True)
