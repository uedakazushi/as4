import sys,time,json
from pathlib import Path
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
sys.path.insert(0,'work')
from importlib import import_module
build_model=lambda unused,name:import_module('830_planar_model').model(name)
start=time.monotonic();D=build_model(False,'planar_simple4');beta=s.Symbol('beta');tt=s.Symbol('t');values={0:1,4:1,5:tt,17:1};K=s.QQ_I.frac_field(tt);CC=D['matrix'].subs({v:values.get(j,0)for j,v in enumerate(D['symbols'])}).applyfunc(s.expand);CD=DomainMatrix.from_Matrix(CC).convert_to(K);SS=CD.extract(list(range(6)),list(range(6)));assert SS.det()!=0;assert(CD.extract(list(range(6,12)),list(range(6,12)))-CD.extract(list(range(6,12)),list(range(6)))*SS.inv()*CD.extract(list(range(6)),list(range(6,12)))).is_zero_matrix
ZD=DomainMatrix.from_Matrix(D['frame']).convert_to(K);R=(ZD*CD.extract(list(range(12)),list(range(6)))).to_list();matrix=[];print('MODEL_READY',time.monotonic()-start,flush=True)
for side in(0,1):
 for j in range(6):
  for aa in range(4):
   row=[K.zero]*64
   for bb,cc in product(range(4),repeat=2):
    co=R[4*bb+cc][j]
    if co:
     word=(aa,bb,cc)if side==0 else(bb,cc,aa);row[16*word[0]+4*word[1]+word[2]]=co
   matrix.append(row)
DM=DomainMatrix(matrix,(48,64),K);E,piv=DM.rref();rank=len(piv);print('CUBIC_RANK',rank,'DIM',64-rank,'SECONDS',time.monotonic()-start,flush=True);BB=E.extract(list(range(rank)),list(range(64)));AA=DM.extract(list(range(48)),list(piv));assert(DM-AA*BB).is_zero_matrix
Path('work/884_planar_simple4_family_report.json').write_text(json.dumps({'rank':rank,'dimension_lower_bound':64-rank,'field':'QQ(i,x)(beta)','parameters':['t'],'uniform_factorization':True,'seconds':round(time.monotonic()-start,2)},indent=2)+'\n');print('GOR_LAST_FAMILY_EXACT_FACTOR_PASS',flush=True)
