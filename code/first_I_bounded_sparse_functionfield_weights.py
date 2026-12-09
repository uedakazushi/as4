"""Read discovered polynomial weights with univariate rational coefficients.
Literal coefficient polynomials are decoded with FLINT; all resulting
polynomials are bounded. Products and final identity are replayed natively.
No recursive traversal or repeated multivariable rational prefix gcds.
"""
import ast
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx

def decode_weight(a,text,coefficient='k'):
 py=text.replace('^','**');root=ast.parse(py,mode='eval').body;names=a.C.names();idx=names.index(coefficient);cctx=fmpq_mpoly_ctx.get((coefficient,));terms={};field_products=0
 def bound(p):
  assert p.degree()<=100
  for v in p.coeffs():assert max(abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length())<=40000
  return p
 def product(p,q):
  nonlocal field_products
  field_products+=1;assert field_products+a.products<=1000000;return bound(p*q)
 def literal(node):
  t=ast.get_source_segment(py,node).replace('**','^');p=fmpq_mpoly(t,cctx);assert p.degrees()[0]<=100;return bound(fmpq_poly([p.to_dict().get((j,),fmpq(0))for j in range(max(0,int(p.degrees()[0]))+1)]))
 stack=[(root,1)]
 while stack:
  node,sign=stack.pop()
  if isinstance(node,ast.BinOp)and isinstance(node.op,(ast.Add,ast.Sub)):
   stack.extend([(node.right,sign if isinstance(node.op,ast.Add)else-sign),(node.left,sign)]);continue
  if isinstance(node,ast.UnaryOp)and isinstance(node.op,(ast.USub,ast.UAdd)):
   stack.append((node.operand,-sign if isinstance(node.op,ast.USub)else sign));continue
  exponent=[0]*len(names);num=fmpq_poly([sign]);den=fmpq_poly([1]);factors=[node]
  while factors:
   v=factors.pop()
   if isinstance(v,ast.BinOp)and isinstance(v.op,ast.Mult):factors.extend([v.right,v.left]);continue
   if isinstance(v,ast.UnaryOp)and isinstance(v.op,(ast.USub,ast.UAdd)):
    if isinstance(v.op,ast.USub):num=-num
    factors.append(v.operand);continue
   if isinstance(v,ast.Name)and v.id!=coefficient:assert v.id in names;exponent[names.index(v.id)]+=1;continue
   if isinstance(v,ast.BinOp)and isinstance(v.op,ast.Pow)and isinstance(v.left,ast.Name)and v.left.id!=coefficient:
    assert v.left.id in names and isinstance(v.right,ast.Constant)and isinstance(v.right.value,int)and 0<=v.right.value<=100;exponent[names.index(v.left.id)]+=v.right.value;continue
   assert all(z.id==coefficient for z in ast.walk(v)if isinstance(z,ast.Name)),'WEIGHT_NOT_A_SUM_OF_COEFFICIENT_TIMES_PHASE_MONOMIALS'
   if isinstance(v,ast.BinOp)and isinstance(v.op,ast.Div):num=product(num,literal(v.left));den=product(den,literal(v.right))
   else:num=product(num,literal(v))
  assert exponent[idx]==0 and max(exponent)<=100;assert den
  if not num:continue
  g=num.gcd(den);num=num//g;den=den//g;key=tuple(exponent)
  if key in terms:
   N,D=terms[key];g=D.gcd(den);num=bound(product(N,den//g)+product(num,D//g));den=product(D,den//g);g=num.gcd(den);num=num//g;den=den//g
  terms[key]=(num,den)
 common=fmpq_poly([1])
 for n,d in terms.values():common=product(common,d//common.gcd(d))
 out={}
 for ex,(n,d)in terms.items():
  p=product(n,common//d)
  for j,c in enumerate(p.coeffs()):
   if c:at=list(ex);at[idx]=j;at=tuple(at);out[at]=out.get(at,fmpq(0))+c
 denominator=a.C.from_dict({tuple(j if h==idx else 0 for h in range(len(names))):c for j,c in enumerate(common.coeffs())if c});value=a.norm(a.C.from_dict(out),denominator);return value,field_products
