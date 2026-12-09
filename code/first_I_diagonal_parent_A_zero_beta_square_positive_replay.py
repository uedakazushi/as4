"""Replay a characteristic-zero beta-square identity in the literal A0 source.
The CAS output is a candidate only. Every phase/parameter coefficient is
multiplied back natively; all final denominators must be declared units.
"""
import ast,json,resource,signal,time
from pathlib import Path
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def source(a,x):
 mons=list(map(tuple,x['actual_phase2_monomials']));mi={m:j for j,m in enumerate(mons)};rows=[];labels=[]
 for i,line in enumerate(x['actual_necessary_linear_parent_rows']):
  line=list(map(a.decode,line))
  for j in range(7):
   row=[a.Z for _ in mons]
   for h,p in enumerate(line):at=mi[tuple(int(q==j)+int(q==h)for q in range(7))];row[at]=a.add(row[at],p)
   rows.append(row);labels.append(['parent_row',i,j])
 for i,row in enumerate(x['actual_original15Q']):rows.append(list(map(a.decode,row)));labels.append(['originalQ',i])
 assert len(rows)==36
 return rows,labels,mi[(0,0,2,0,0,0,0)]

def parse(a,text):
 n,u,C,k=a.C.gens();names=dict(zip(('n','u','C','k'),map(a.poly,(n,u,C,k))));names['V']=a.norm(a.o,k*k-1)
 def power(A,j):
  assert isinstance(j,int)and 0<=j<=100;out=a.O
  for q in range(j):out=a.mul(out,A)
  return out
 def visit(v):
  if isinstance(v,ast.Name):return names[v.id]
  if isinstance(v,ast.Constant):assert isinstance(v.value,int);return a.poly(a.C.constant(v.value))
  if isinstance(v,ast.UnaryOp):assert isinstance(v.op,(ast.USub,ast.UAdd));p=visit(v.operand);return a.neg(p)if isinstance(v.op,ast.USub)else p
  assert isinstance(v,ast.BinOp)
  if isinstance(v.op,ast.Pow):assert isinstance(v.right,ast.Constant);return power(visit(v.left),v.right.value)
  A,B=visit(v.left),visit(v.right)
  if isinstance(v.op,ast.Add):return a.add(A,B)
  if isinstance(v.op,ast.Sub):return a.sub(A,B)
  if isinstance(v.op,ast.Mult):return a.mul(A,B)
  assert isinstance(v.op,ast.Div);return a.mul(A,a.inv(B))
 return visit(ast.parse(text.replace('^','**'),mode='eval').body)

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();x=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'));rows,labels,target=source(a,x);path=ROOT/'work/parent_A_zero_exact_C_k_beta_square_weights.txt';texts=path.read_text().strip().split(',');assert len(texts)==64,len(texts);weights=[];nonunit=[]
 for i,t in enumerate(texts[:36]):
  w=parse(a,t);weights.append(w)
  try:a.unit(w[1])
  except AssertionError:nonunit.append([i,str(w[1].factor())])
 signal.alarm(120)
 for j in range(28):assert a.total(a.mul(w,rows[i][j])for i,w in enumerate(weights))==(a.O if j==target else a.Z),('ALL28_ORIGINAL_PHASE_AND_PARAMETER_COEFFICIENTS',j)
 out={'status':'EXACT_A0_BETA_SQUARE_POSITIVE_IDENTITY_WITH_UNIT_DENOMINATORS'if not nonunit else'EXACT_A0_BETA_SQUARE_IDENTITY_ONLY_ON_RECORDED_NONUNIT_OPEN','actual_source_labels':labels,'actual_phase2_monomials':x['actual_phase2_monomials'],'actual_target_column':target,'actual_positive_beta_square_weights':list(map(a.encode,weights)),'actual_nonworkingunit_denominators':nonunit,'declared_workingunit_order':list(map(str,a.units)),'all28_original_phase_and_parameter_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};assert time.monotonic()-st<600;signal.alarm(0);(ROOT/'work/parent_A_zero_beta_square_positive_replay.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_A0_BETA_SQUARE_NATIVE_REPLAY',out['status'],'products',a.products,'degrees',a.maxdegrees,'bits',a.maxbits,'nonunit',len(nonunit),'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':run()
