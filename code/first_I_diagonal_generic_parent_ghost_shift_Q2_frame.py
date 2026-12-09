"""Ghost-aligned quadratic source and exact row/column content frame.

phi2=(A3+A*C*u+u)*z2,phi3=A2*z2+z3;phi0/phi1 unchanged.
All contents retained for conversion back. No AS/exhaustion claim.
Native/source100degree/40000bit;integer24000/40000bit;100000terms/
1mproducts;120s per row/600s total/2GiB.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));text=(ROOT/'work/first_I_diagonal_generic_parent_primitive_polynomial_QP.json').read_text();de=json.JSONDecoder();C=fmpq_mpoly_ctx.get(('n','u','A','C','k'));n,u,A,cc,k=C.gens();F=A**3+A*cc*u+u;G=A*A;z,o=C.constant(0),C.constant(1);products=0;md=[0]*5;mt=0
 def bound(p):
  nonlocal mt
  dd=p.to_dict();mt=max(mt,len(dd));assert len(dd)<=100000
  for i,a in enumerate(p.degrees()):md[i]=max(md[i],int(a));assert a<=24000
  assert all(abs(int(v.numerator)).bit_length()<=40000 and int(v.denominator).bit_length()<=40000 for v in dd.values());return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def dec(c):assert not c['imag']and c['den']==[[[0]*5,'1']];return bound(C.from_dict({tuple(m):fmpq(v)for m,v in c['real']}))
 def enc(p):return{'real':[[list(map(int,m)),str(v)]for m,v in sorted(p.to_dict().items())],'imag':[],'den':[[[0]*5,'1']]}
 mons=[(2,0,0,0),(1,1,0,0),(1,0,1,0),(1,0,0,1),(0,2,0,0),(0,1,1,0),(0,1,0,1),(0,0,1,1),(0,0,0,2)];pos=text.index('"Q":')+4
 while text[pos].isspace():pos+=1
 assert text[pos]=='[';pos+=1;rows=[];contents=[]
 for j in range(15):
  signal.alarm(120)
  while text[pos].isspace()or text[pos]==',':pos+=1
  row,pos=de.raw_decode(text,pos);q={tuple(m):dec(c)for m,c in row};out=dict(q)
  def get(m):return q.get(m,z)
  out[(1,0,1,0)]=bound(mul(F,get((1,0,1,0)))+mul(G,get((1,0,0,1))));out[(0,1,1,0)]=bound(mul(F,get((0,1,1,0)))+mul(G,get((0,1,0,1))));out[(0,0,1,1)]=bound(mul(F,get((0,0,1,1)))+mul(2*G,get((0,0,0,2))));ghost=bound(mul(mul(F,F),get((0,0,2,0)))+mul(mul(F,G),get((0,0,1,1)))+mul(mul(G,G),get((0,0,0,2))));assert not ghost,'ghost is not a fullQ point;do not claim ghost alignment'
  out.pop((0,0,2,0),None);gc=z
  for m in mons:gc=gc.gcd(out.get(m,z))
  assert gc;rr=[]
  for m in mons:q=out.get(m,z);qq=bound(q//gc);assert mul(qq,gc)==q;rr.append(qq)
  rows.append(rr);contents.append(gc);print('GENERAL_PARENT_GHOST_Q2',j,'maxterms',max(len(p.to_dict())for p in rr),'seconds',time.monotonic()-st,flush=True);assert time.monotonic()-st<600
 columns=[]
 for col in range(9):
  gc=z
  for row in rows:gc=gc.gcd(row[col])
  assert gc;columns.append(gc)
  for row in rows:q=row[col];row[col]=bound(q//gc);assert mul(row[col],gc)==q
 out={'status':'EXACT_GENERAL_PARENT_GHOST_SHIFT_REMOVES_GHOST_SQUARE_AND_RETAINS_Q2_CONTENT_FACTORS','parameters':['n','u','A','C','k'],'phase_substitution':'phi2=F*z2,phi3=A2*z2+z3;F=A3+A*C*u+u;phi0/phi1 unchanged','all15_ghost_square_coefficients_exact_zero':True,'quadratic_monomials':[list(m)for m in mons],'primitive_coefficient_matrix':[[enc(c)for c in row]for row in rows],'actual_row_contents_after_ghost_shift':[enc(c)for c in contents],'actual_column_contents':[enc(c)for c in columns],'actual_phi0square_target_column':0,'matrix_max_terms_after_row_column_primitive':max(len(c.to_dict())for row in rows for c in row),'integerclearing_max_degree':md,'integerclearing_max_terms':mt,'integer_products':products,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/first_I_diagonal_generic_parent_ghost_shift_Q2_frame.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'maxterms',out['matrix_max_terms_after_row_column_primitive'],flush=True);return out


if __name__=='__main__':run()
