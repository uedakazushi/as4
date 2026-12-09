"""Exact Laurent-unit column reduction of the 5+7 character kernel basis."""
import sys,json,gzip,time,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as sy
from flint import fmpq,fmpq_poly
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();rec=json.loads(gzip.decompress(Path('work/2549_form_III_J_character_kernel.json.gz').read_bytes()));z=sy.Symbol('z',real=True);weights=rec['kernel_characters'];old=sy.Matrix([[sy.sympify(c,locals={'z':z})for c in row]for row in rec['polynomial_kernel']])
def to_poly(expr):
 pp=sy.Poly(expr,z,domain=sy.QQ);return fmpq_poly([fmpq(str(pp.nth(j)))for j in range(pp.degree()+1)])if pp else fmpq_poly([])
cols=[[to_poly(old[i,j])for i in range(66)]for j in range(12)];initial_degrees=[max(p.degree()for p in col)for col in cols];operations=[]
def primitive(j):
 nonzero=[p for p in cols[j]if p];assert nonzero
 valuation=min(next(k for k in range(p.degree()+1)if p[k])for p in nonzero)
 if valuation:cols[j]=[p.right_shift(valuation)for p in cols[j]];operations.append({'op':'divide_by_z_power','column':j,'power':valuation})
def lead(j):
 degree=max(p.degree()for p in cols[j]);position=max(i for i,p in enumerate(cols[j])if p.degree()==degree);return degree,position,cols[j][position][degree]
for j in range(12):primitive(j)
steps=0
while True:
 collision=None;leaders=[lead(j)for j in range(12)]
 for i in range(12):
  for j in range(i+1,12):
   if weights[i]==weights[j]and leaders[i][1]==leaders[j][1]:collision=(i,j);break
  if collision:break
 if collision is None:break
 i,j=collision
 if leaders[i][0]>leaders[j][0]:i,j=j,i
 di,pi,ci=leaders[i];dj,pj,cj=leaders[j];power=dj-di;co=cj/ci;cols[j]=[pp-co*qq.left_shift(power)for pp,qq in zip(cols[j],cols[i])];operations.append({'op':'subtract_shifted_column','target':j,'source':i,'power':power,'coefficient':str(co)});primitive(j);steps+=1;assert steps<10000
reduced=sy.Matrix([[sum(sy.Rational(str(co))*z**e for e,co in enumerate(cols[j][i]))for j in range(12)]for i in range(66)]);field=sy.QQ.frac_field(z);change=DM.eye(12,field).to_Matrix()
for op in operations:
 if op['op']=='divide_by_z_power':change[:,op['column']]=change[:,op['column']]/z**op['power']
 else:change[:,op['target']]=change[:,op['target']]-sy.Rational(op['coefficient'])*z**op['power']*change[:,op['source']]
OO=DM.from_Matrix(old).convert_to(field);TT=DM.from_Matrix(change).convert_to(field);RR=DM.from_Matrix(reduced).convert_to(field);assert(OO*TT-RR).is_zero_matrix and TT.det();den=sy.factor(TT.det().as_expr());final_degrees=[lead(j)[0]for j in range(12)];native=native_pfaffians(reduced,(z,),());counts=[0,0]
for ix,pp in native['sources']:
 char=sum(rec['frame_characters'][j]for j in ix)%2
 for mon in pp.to_dict():assert sum(weights[j]*int(mon[j])for j in range(12))%2==char
 counts[char]+=len(pp.to_dict())
report={**rec,'status':'PASS_EXACT_CHARACTER_POLYNOMIAL_BASIS_REDUCTION','scope':'Exact invertibleQQ[z,z^-1]characterbasisreduction only; candidatecoverage stillopen','initial_column_degrees':initial_degrees,'reduced_column_degrees':final_degrees,'reduction_steps':steps,'column_operations':operations,'old_to_reduced_top_basis':[[str(sy.cancel(c))for c in row]for row in change.tolist()],'reduction_determinant':str(den),'polynomial_kernel':[[str(c)for c in row]for row in reduced.tolist()],'Pfaffian_parameter_monomials_by_character':counts,'seconds':time.monotonic()-start};Path('work/2555_character_kernel_polynomial_reduction.json.gz').write_bytes(gzip.compress(json.dumps(report,separators=(',',':')).encode(),9,mtime=0));print('EXACT_CHARACTER_KERNEL_COLUMN_REDUCTION','OLDDEGREES',initial_degrees,'NEWDEGREES',final_degrees,'STEPS',steps,'DET',den,'OLDPFMONS',rec['Pfaffian_parameter_monomials_by_character'],'NEWPFMONS',counts,'SECONDS',time.monotonic()-start,flush=True)
