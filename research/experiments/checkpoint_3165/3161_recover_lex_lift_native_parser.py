from pathlib import Path
prefix=Path('work/3158_conditional7_QQ_lift.py').read_text().split("script='ring R=")[0]
exec(compile(prefix,'ordered_lex_source_polynomials_only','exec'))
import ast
sys.setrecursionlimit(10000)
ctx2=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(11))+('hh','xi','eta'),ordering='lex');gg=ctx2.gens();LC,z0,z1,dec=make_DLC_Laurent_space(ctx2);p0=ctx2.constant(0);p1=ctx2.constant(1);envpoly=dict(zip([str(v)for v in gg],gg))
def exact(a,b):
 q,r=divmod(a,b);assert not r;return q
class RF:
 __slots__=('n','d')
 def __init__(self,n,d=None):self.n=n;self.d=p1 if d is None else d;assert self.d
 def add(self,b,minus=False):
  bn=-b.n if minus else b.n
  if self.d==b.d:return RF(self.n+bn,self.d)
  g=self.d.gcd(b.d);a1=exact(self.d,g);b1=exact(b.d,g);return RF(self.n*b1+bn*a1,a1*b.d)
 def mul(self,b):
  if self.d==1 and b.d==1:return RF(self.n*b.n)
  g1=self.n.gcd(b.d);g2=b.n.gcd(self.d);return RF(exact(self.n,g1)*exact(b.n,g2),exact(self.d,g2)*exact(b.d,g1))
 def div(self,b):
  assert b.n and all(not any(m[:12])for m in b.n.monoms());return self.mul(RF(b.d,b.n))
 def normalize(self):
  if not self.n:return RF(p0)
  g=self.n.gcd(self.d);return RF(exact(self.n,g),exact(self.d,g))
def parse_native(expr):
 text=expr.replace('^','**');root=ast.parse(text,mode='eval').body;poly={};stack=[(root,False)]
 while stack:
  node,done=stack.pop()
  if isinstance(node,ast.Constant):assert type(node.value)is int;poly[node]=True
  elif isinstance(node,ast.Name):assert node.id in envpoly;poly[node]=True
  elif isinstance(node,ast.UnaryOp):
   assert isinstance(node.op,(ast.USub,ast.UAdd))
   if not done:stack.append((node,True));stack.append((node.operand,False))
   else:poly[node]=poly[node.operand]
  elif isinstance(node,ast.BinOp):
   assert isinstance(node.op,(ast.Add,ast.Sub,ast.Mult,ast.Div,ast.Pow))
   if not done:stack.append((node,True));stack.append((node.right,False));stack.append((node.left,False))
   elif isinstance(node.op,(ast.Add,ast.Sub,ast.Mult)):poly[node]=poly[node.left]and poly[node.right]
   elif isinstance(node.op,ast.Pow):poly[node]=poly[node.left]and isinstance(node.right,ast.Constant)and type(node.right.value)is int and node.right.value>=0
   else:poly[node]=False
  else:raise ValueError(type(node).__name__)
 values={};stack=[(root,False)]
 while stack:
  node,done=stack.pop()
  if poly[node]:
   if isinstance(node,ast.Constant):v=ctx2.constant(node.value)
   elif isinstance(node,ast.Name):v=envpoly[node.id]
   else:v=fmpq_mpoly(text[node.col_offset:node.end_col_offset].replace('**','^'),ctx2)
   values[node]=RF(v);continue
  if isinstance(node,ast.UnaryOp):
   if not done:stack.append((node,True));stack.append((node.operand,False))
   else:
    a=values.pop(node.operand);values[node]=RF(-a.n if isinstance(node.op,ast.USub)else a.n,a.d)
   continue
  if not done:stack.append((node,True));stack.append((node.right,False));stack.append((node.left,False));continue
  a=values.pop(node.left);b=values.pop(node.right)
  if isinstance(node.op,ast.Add):r=a.add(b)
  elif isinstance(node.op,ast.Sub):r=a.add(b,True)
  elif isinstance(node.op,ast.Mult):r=a.mul(b)
  elif isinstance(node.op,ast.Div):r=a.div(b)
  else:
   assert b.n.total_degree()==b.d.total_degree()==0;k=b.n.leading_coefficient()/b.d.leading_coefficient();assert k.denominator==1;k=int(k)
   r=RF(a.n**k,a.d**k)if k>=0 else RF(a.d**(-k),a.n**(-k))
  values[node]=r
 return values[root].normalize()
raw=Path('work/3158_conditional7_QQ_lift_CAS.txt').read_text();assert all('COND7_TARGET_LIFT_PASS '+str(j)in raw.splitlines()for j in range(1,5));records=[[]for _ in range(4)];N=0
for line in raw.splitlines():
 if not line.startswith('COND7_WEIGHT '):continue
 _,j,i,expr=line.split(' ',3);r=parse_native(expr);assert all(not any(m[:12])for m in r.d.monoms());records[int(j)-1].append({'source':int(i)-1,'numerator':str(r.n),'denominator':str(r.d)});N+=1
 if N%5==0:print('LEX_LIFT_NATIVE_PARSED',N,time.monotonic()-start,flush=True)
sources=[LC(ctx2.from_dict(p.to_dict()))for p in polys]+[LC(gg[11]*ctx2.from_dict(P.to_dict())-1)];targets=[gg[0],gg[2],gg[5],gg[9]**2+gg[-2]*gg[9]+gg[-1]];factors=[gg[-2]**2-4*gg[-1],gg[-1]-gg[-2]+1,9*gg[-1]-2*gg[-2]**2-gg[-2]+1];cleared=[]
for j,rr in enumerate(records):
 H=p1;residual=[]
 for r in rr:
  d=fmpq_mpoly(r['denominator'],ctx2);p=LC(d).p
  for F in factors:
   while p.total_degree()>0:
    q,rem=divmod(p,F)
    if rem:break
    p=q
  p=p/p.leading_coefficient();residual.append(p);H=exact(H,H.gcd(p))*p;H=H/H.leading_coefficient()
 answer=z0;weights=[]
 for r,h in zip(rr,residual):
  u=exact(fmpq_mpoly(r['denominator'],ctx2),h);assert LC(u).unit();w=LC(exact(H,h)*fmpq_mpoly(r['numerator'],ctx2))*LC(u).inverse_unit();answer=answer+w*sources[r['source']];weights.append([r['source'],w.encode()])
 assert not(answer-LC(H)*LC(targets[j]));cleared.append({'target':j,'multiplier':str(H),'multiplier_degree':int(H.total_degree()),'weights':weights});print('FULL_NATIVE_LEX_CLEARED_IDENTITY_PASS',j,H.total_degree(),len(H),time.monotonic()-start,flush=True)
report={'status':'RECOVERED_LEX_ALL_FOUR_NATIVE_QQ_CLEARED_IDENTITIES_PASS','identities':cleared,'source_polynomials':[str(p)for p in polys]+['hh*('+str(P)+')-1'],'target_polynomials':[str(p)for p in targets],'source_descriptors':descriptors,'records':records,'seconds':time.monotonic()-start};Path('work/3161_recovered_lex_conditional7.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
