import sys,json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
from itertools import combinations
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import quotient
j=s.Symbol('j');K=s.QQ_I.frac_field(j);e=s.I;D=build_model(False,'simple3_lambda3');v=D['symbols'];c=-((e+1)*j+e)/2;values={v[0]:0,v[1]:0,v[6]:0,v[2]:1,v[3]:(e-1)*j,v[4]:2*c,v[5]:c,v[7]:0,v[8]:2*j,v[9]:0,v[10]:e*j,v[13]:j,v[11]:0,v[12]:0,v[14]:0};C=D['matrix'].subs(values,simultaneous=True).applyfunc(s.expand);DC=DM.from_Matrix(C).convert_to(K);assert DC.rank()==6;P=s.factor(D['pfaffian'].as_expr().subs(values,simultaneous=True));print('TRUE_CURVE_P',P,flush=True);R=D['frame']*C[:,[3,4,5]];words=[(a,b)for a in range(3)for b in range(3)];rows=[[K.from_sympy(s.expand(R[4*a+b,col]))for a,b in words]for col in range(3)];E,piv=DM(rows,(3,9),K).rref();assert len(piv)==3;print('QUOTIENT_B_RELATIONS',[[str(K.to_sympy(c))for c in row]for row in E.to_list()],flush=True);rels=[[(a,b,co)for(a,b),co in zip(words,row)if co]for row in E.to_list()]
def hilbertN(rel,K,last,n):
 mult={q:{q:K.one}for q in range(n)};dims=[1,n];stages=[]
 for degree in range(2,last+1):
  data={}
  for prefix in range(dims[degree-2]):
   for ell,row in enumerate(rel):
    coeff={}
    for a,b,co in row:
     for k,value in mult[n*prefix+a].items():coeff[n*k+b]=coeff.get(n*k+b,K.zero)+co*value
    coeff={q:co for q,co in coeff.items()if co}
    if coeff:data[len(rel)*prefix+ell]=coeff
  mult,free,piv=quotient(data,n*dims[degree-1],K);dims.append(len(free));print('QUOTIENT_B_DEGREE',degree,'DIM',dims[-1],flush=True)
 return dims
hb=hilbertN(rels,K,7,3);data=json.loads(Path('work/1535_lambda3_allzero_normal_determinants_report.json').read_text());loc=dict(zip(map(str,v),v));detL=s.factor(s.sympify(data['detL'],locals=loc).subs(values,simultaneous=True));detR=s.factor(s.sympify(data['detR'],locals=loc).subs(values,simultaneous=True));print('TRUE_CURVE_GRAPH_DETS',detL,detR,flush=True);Path('work/1555_lambda3_allzero_true_curve_quotient_report.json').write_text(json.dumps({'scope':'Genericonebranchtrueoddcurvev2one,high0example;allhighsquotientBsame;notwholeallzeroASclassification','values':{str(q):str(p)for q,p in values.items()},'P':str(P),'B_relations':[[str(K.to_sympy(c))for c in row]for row in E.to_list()],'H_B':hb,'detL':str(detL),'detR':str(detR)},indent=2)+'\n')
