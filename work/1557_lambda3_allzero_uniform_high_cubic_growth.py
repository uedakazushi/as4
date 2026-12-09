import sys,json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import hilbert
j,h=s.symbols('j h');e=s.I;K=s.QQ_I.frac_field(j);D=build_model(False,'simple3_lambda3');v=D['symbols'];c=-((e+1)*j+e)/2;values={v[0]:0,v[1]:0,v[6]:0,v[2]:1,v[3]:(e-1)*j,v[4]:2*c,v[5]:c,v[7]:0,v[8]:2*j,v[9]:0,v[10]:e*j,v[13]:j};C=D['matrix'].subs(values,simultaneous=True).applyfunc(s.expand);X=[0,1,2,6,7,9];Y=[3,4,5,8,10,11];B=DM.from_Matrix(C.extract(X,Y)).convert_to(K);N=B.extract([0,1,2],[0,1,2]);M=B.extract([0,1,2],[3,4,5]);TT=(-N.inv()*M).vstack(DM.eye(3,K));cols=[]
for high in(v[11],v[12],v[14]):
 E=DM.from_Matrix(C.extract(Y,Y).diff(high)).convert_to(K);S=TT.transpose()*E*TT;cols.append([S.to_list()[a][b]for a,b in((0,1),(0,2),(1,2))])
HH=DM(cols,(3,3),K).transpose();rows=HH.to_list();assert all(not row[0]for row in rows);minors=[]
for a,b in combinations(range(3),2):
 co=rows[a][1]*rows[b][2]-rows[a][2]*rows[b][1];expr=s.factor(K.to_sympy(co));print('HIGH_RANK2_MINOR',a,b,expr,flush=True);minors.append(expr)
nonzero=[s.fraction(s.cancel(q))[0]for q in minors if q!=0];g=s.Poly(nonzero[0],j,domain=s.QQ_I)
for q in nonzero[1:]:g=g.gcd(s.Poly(q,j,domain=s.QQ_I))
print('HIGH_MINOR_GCD',s.factor(g.as_expr()),flush=True);K2=s.QQ_I.frac_field(j,h);C=C.subs({v[11]:h,v[12]:0,v[14]:0});R=D['frame']*C[:,:6];rel=[[(word//4,word%4,K2.from_sympy(s.expand(R[word,col])))for word in range(16)if R[word,col]!=0]for col in range(6)];dims,stages=hilbert(rel,K2,3);print('ALLZERO_UNIFORM_HIGH_CUBIC_H_A',dims,flush=True);Path('work/1557_lambda3_allzero_uniform_high_cubic_growth_report.json').write_text(json.dumps({'scope':'QQI(j,h)exactgenericrank,alloriginalrelationmapschecked;uniformlowerboundonmodel-definedbase;highrankexceptiongcdexplicit','high_rank2_minors':list(map(str,minors)),'high_minor_gcd':str(s.factor(g.as_expr())),'H_A_generic':dims,'stages':stages},indent=2)+'\n')
