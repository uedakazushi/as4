exec(open('work/5095_third_S_coordinate_and_even_Y_gcd.py').read().split('gcd=None')[0])
from exact_iterated_quadratic_algebra import full_norm
from first_I_resonant_third_degree2_Koszul import encode
r=K.generator;alpha=3+2*r;delta=3-2*r;c=25-35*r/2;b=delta**3;tt=r/(2*delta**2)
def run(name,base,at,zz):
 rr=base(r);dd=base(delta);bb=base(b);t=base(tt);YY=zz/(t*(1-bb/at**2));cache={}
 def leaf(v):
  key=(str(v.real),str(v.imag),str(v.den))
  if key not in cache:
   def pp(p):return sum((base(int(co.numerator))/int(co.denominator)*at**int(e[0])for e,co in p.to_dict().items()),base.zero)
   cache[key]=(pp(v.real)+base(S.I)*pp(v.imag))/pp(v.den)
  return cache[key]
 def kv(v):return leaf(v.a)+rr*leaf(v.b)
 def ev(v):return kv(v.a)+YY*kv(v.b)
 assert YY*YY==kv(E.square)
 sq=ev(F.square)
 if sq:
  J=IteratedQuadraticAlgebra(base,sq);eta=J.generator
 else:J=base;eta=J.zero
 def fv(v):return J(ev(v.a))+eta*J(ev(v.b))
 ww=[fv(v)for v in W];cc=[[fv(v)for v in row]for row in C]
 pp=fv(P);assert not pp
 def rref(rows):
  a=[list(row)for row in rows];nr,nc=len(a),len(a[0]);rank=0;piv=[]
  for j in range(nc):
   idx=next((i for i in range(rank,nr)if full_norm(a[i][j])),None)
   if idx is None:
    assert all(not a[i][j]for i in range(rank,nr)),('NONZERO_NONUNIT_REMAINDER',name,rank,j)
    continue
   a[rank],a[idx]=a[idx],a[rank];iv=J.one/a[rank][j];a[rank]=[v*iv for v in a[rank]]
   for i in range(nr):
    if i!=rank and a[i][j]:
     v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[rank])]
   piv.append(j);rank+=1
   if rank==nr:break
  assert all(not v for row in a[rank:]for v in row)
  return rank,piv
 ranks=[]
 for d in[1,2,3,4]:
  rows=[[ww[i*4**(4-d)+j]for j in range(4**(4-d))]for i in range(4**d)]
  rank,piv=rref(rows);ranks.append(rank)
 cr,cp=rref(cc);rrank,rp=rref([[fv(v)for v in row]for row in R]);print('EXACT_PZERO_RANKS',name,'eta0',not sq,'top',ranks,'C',cr,'first6R',rrank,time.monotonic()-st,flush=True)
 return {'name':name,'eta_zero':not sq,'top_flattening_ranks':ranks,'compact_C_rank':cr,'first6_R_rank':rrank}
out=[]
for sign in[1,-1]:out.append(run('X9_Z'+str(sign)+'6r',K,delta,sign*6*r))
out.append(run('X1_Zminus2r',K,-delta,-2*r))
L=IteratedQuadraticAlgebra(K,34);at=L(c/5)*(6+L.generator);out.append(run('X17_Zminus34r',L,at,L(-34*r)))
Path('work/5109_third_Pzero_exact_top_ranks.json').write_text(json.dumps({'status':'EXACT_DISCOVERY_THIRD_FOUR_PZERO_CLASS_RANKS','cases':out,'seconds':time.monotonic()-st},indent=2)+'\n')
