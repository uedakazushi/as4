import sys,json,time
from pathlib import Path
ns={};exec(Path('work/2626_y_line_actual_extra_family.py').read_text().split('mode=sys.argv')[0],ns);globals().update(ns)
from apolar_linear_multivariate_filtration import certify_apolar_linear_multivariate_filtration
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert
start0=time.monotonic();dummy=s.Symbol('t',real=True)
ww=[s.expand(K.to_sympy(co).subs(r,-2))for co in W]
R0=DM.from_Matrix(s.Matrix([[s.expand(K.to_sympy(co).subs(r,-2))for co in row]for row in relations.to_list()])).convert_to(s.QQ_I)
orth=R0.transpose().nullspace().to_Matrix();B=GaussianMultivariateFunctionField(dummy)
dual=[[(i,j,B.from_sympy(orth[k,4*i+j]))for i,j in itertools.product(range(4),repeat=2)if orth[k,4*i+j]]for k in range(orth.rows)]
HD,steps=hilbert(dual,B,5);assert HD==[1,4,6,4,1,0];print('ACTUAL_QI_QUADRATIC_DUAL_146410_PASS',flush=True)
known=[s.Matrix([0,0,1,0]),s.Matrix([0,1,-1,0]),s.Matrix([1,s.I,1,s.I]),s.Matrix([1,-s.I,1,-s.I])]
gf=json.loads(Path('work/2633_y_extra_GF_cycle_filtration_2.json').read_text());oldtable={int(i):e for i,e in gf['filtration']['table'].items()}
spaces={0:s.zeros(0,4)};points=[];table={}
for idx in oldtable:
 node=gf['nodes'][idx];ids=node['origin']['span_points'];raw=s.Matrix.vstack(*[known[j].T for j in ids]);RR,piv=raw.rref();spaces[idx]=RR[:len(piv),:]
for idx,(smaller,row,target)in oldtable.items():
 points.append(spaces[idx][row,:].T);table[idx]=(smaller,len(points)-1,target)

from flint import fmpq
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
class RationalField:
 zero=fmpq(0);one=fmpq(1)
 def __call__(self,c):
  if isinstance(c,(int,fmpq)):return fmpq(c)
  c=s.Rational(c);return fmpq(int(c.p),int(c.q))
B0=RationalField();F=NativeQuadraticFunctionField(B0,-1)
def cv(c):
 co=s.QQ_I.from_sympy(s.expand(c));return NativeQuadraticFraction(F,B0(co.x),B0(co.y))
prime=1009;im=469
def sample(c):
 return (int(c.a.numerator)*pow(int(c.a.denominator),-1,prime)+im*int(c.b.numerator)*pow(int(c.b.denominator),-1,prime))%prime
Fspaces={j:[[cv(c)for c in row]for row in S.tolist()]for j,S in spaces.items()}
Fpoints=[[cv(c)for c in p]for p in points]
def unit(n):assert isinstance(n,fmpq)and n
fil=certify(list(map(cv,ww)),F,sample,prime,Fspaces,Fpoints,table,int(gf['filtration']['full']),unit_callback=unit)
norms=fil.pop('pivot_norms');assert norms
print('ACTUAL_QI_ALL_NINE_NATIVE_COLONS_KOSZUL_AS4_PASS',len(norms),time.monotonic()-start0,flush=True)
report={'status':'PASS_ACTUAL_CLOSED_Y_MINUS_ONE_EXTRA_AS4','scope':'One constructed r=-2,y=-1 AS4 object, no ambient coverage/global family AS claim','P':'-64','compact_u':['3','0','4','-3','0','-1','1','-3','-2','-7/2','1','1'],'dual_H':HD,'filtration':fil,'spaces':{j:[[str(c)for c in row]for row in S.tolist()]for j,S in spaces.items()},'points':[[str(c)for c in p]for p in points],'nonzero_constant_QQ_norms':list(map(str,norms)),'original_W_sample':list(map(str,ww)),'seconds':time.monotonic()-start0}
Path('work/2635_extra_y_sample_native_Koszul.json').write_text(json.dumps(report,indent=2)+'\n')
