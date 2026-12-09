import sys,json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
from exact_gaussian_rational_function import GaussianRationalFunctionField
j=s.Symbol('j');e=s.I;K=s.QQ_I.frac_field(j);F=GaussianRationalFunctionField(j);D=build_model(False,'simple3_lambda3');v=D['symbols'];c=-((e+1)*j+e)/2;values={v[0]:0,v[1]:0,v[6]:0,v[2]:1,v[3]:(e-1)*j,v[4]:2*c,v[5]:c,v[7]:0,v[8]:2*j,v[9]:0,v[10]:e*j,v[13]:j};C=D['matrix'].subs(values,simultaneous=True).applyfunc(s.expand);X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];B=DM.from_Matrix(C.extract(X,Y)).convert_to(K);N=B.extract([0,1,2],[0,1,2]);M=B.extract([0,1,2],[3,4,5]);TT=(-N.inv()*M).vstack(DM.eye(3,K));co=[]
for h in(v[11],v[12],v[14]):
 E=DM.from_Matrix(C.extract(Y,Y).diff(h)).convert_to(K);Q=TT.transpose()*E*TT;co.append([Q.to_list()[a][b]for a,b in((0,1),(0,2),(1,2))])
E,piv=DM(co,(3,3),K).transpose().rref();print('ALLZERO_TRUE_HIGH_RANK',len(piv),'RREF',[[str(K.to_sympy(q))for q in row]for row in E.to_list()],flush=True);R0=(D['frame']*C).subs({v[11]:0,v[12]:0,v[14]:0})[:,:6];rels=[]
for col in range(6):
 rel=[]
 for word in range(16):
  q=F.from_sympy(s.expand(R0[word,col]))
  if q:rel.append((word//4,word%4,q))
 rels.append(rel)
dims,stages=hilbert(rels,F,6);print('ALLZERO_TRUE_HIGHZERO_H_A',dims,flush=True);Path('work/1556_lambda3_allzero_true_high_and_growth_report.json').write_text(json.dumps({'scope':'Onecorrectallzero-oddcurvebranchwithv2one;highkernelgenericandhighzerogenericgrowthonly','high_rank':len(piv),'high_rref':[[str(K.to_sympy(q))for q in row]for row in E.to_list()],'H_A_highzero':dims,'stages':stages},indent=2)+'\n')
