exec(open('work/5095_third_S_coordinate_and_even_Y_gcd.py').read().split('gcd=None')[0])
from first_I_resonant_third_degree2_Koszul import encode
r=K.generator;alpha=3+2*r;delta=3-2*r;au=alpha**3*u
@functools.cache
def powau(e):return au**e
cache={}
def leaf(v):
 key=(str(v.real),str(v.imag),str(v.den))
 if key not in cache:
  def pp(p):return sum((K(int(co.numerator))/int(co.denominator)*powau(int(e[0]))for e,co in p.to_dict().items()),K.zero)
  cache[key]=(pp(v.real)+K(S.I)*pp(v.imag))/pp(v.den)
 return cache[key]
def kk(v):return leaf(v.a)-r*leaf(v.b)
def ee(v):return E(kk(v.a))+E.generator*E(alpha**4*kk(v.b))
def ff(v):return F(ee(v.a))+F.generator*F(ee(v.b)/alpha)
assert kk(E.square)==alpha**8*E.square
assert ee(F.square)==E(F.square/alpha**2)
print('PASS_R_CHOICE_ELLIPTIC_AND_ETA_REPARAMETRIZATION',time.monotonic()-st,flush=True)
# Both choices of r describe the same original top, with the actual diagonal h-gauge.
gw=[0,2,2,1];seen={}
for j,v in enumerate(W):
 key=json.dumps(encode(v))
 if key not in seen:seen[key]=ff(v)
 weight=sum(gw[t]for t in[j//64,j//16%4,j//4%4,j%4])
 assert seen[key]==v/F(alpha**weight),(j,weight)
print('PASS_R_CHOICE_ALL256_ACTUAL_TENSOR_DIAGONAL_IDENTITY',len(seen),time.monotonic()-st,flush=True)
