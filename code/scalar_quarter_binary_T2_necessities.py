"""Literal characteristic-zero necessities and growth exclusion for the closed T=2 fiber."""
import sys,json,gzip,time,itertools,hashlib
from pathlib import Path
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mat,nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES

def verify_B(ROOT,literal):
 data_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json';assert hashlib.sha256(data_path.read_bytes()).hexdigest()==literal['original_kernel_input_sha256'];data=json.loads(data_path.read_text());t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in data['kernel_record']['kernel']]);native=native_pfaffians(N,(t,),());cx=native['context'];gen=cx.gens()
 def reduce2(q):
  out={}
  for m,c in q.to_dict().items():
   e=int(m[12]);mon=m[:12]+(e%2,);out[mon]=out.get(mon,fmpq(0))+c*2**(e//2)
  return cx.from_dict({m:c for m,c in out.items()if c})
 pf=native['pfaffian'];P=reduce2(native['SS']);sources=[]
 for meta in literal['source_metadata']:
  q=reduce2(pf(tuple(meta['pfaffian_indices']))*gen[meta['top_multiplier']]*gen[12]**meta['parameter_power']);sources.append(q/fmpq(meta['QQ_normalization']))
 quads=[]
 for h,terms in enumerate(literal['quadrics']):
  quad=cx.constant(0)
  for j,c in terms:
   meta=literal['target_B_monomials'][j];i,k=meta['B_monomial'];quad+=gen[i]*gen[k]*gen[12]**meta['parameter_power']*fmpq(c)
  answer=sum((sources[j]*fmpq(c)for j,c in literal['original_witnesses'][h]),cx.constant(0));assert answer==reduce2(P*quad);quads.append(quad)
 D,e,l,m,t=s.symbols('D e l m t');sub={s.Symbol('v1'):(D-e)/4,s.Symbol('v8'):(D+3*e)/8,s.Symbol('v2'):l,s.Symbol('v9'):m}
 def red(q):return s.Poly(s.expand(q),t).rem(s.Poly(t*t-2,t)).as_expr().expand()
 qq=[red(s.sympify(str(q).replace('^','**')).subs(sub))for q in quads];R=300*qq[0];G=75*qq[1];H=150*qq[3];F=(3*R+1200*qq[2])/4
 assert red(R-(25*D*D+75*e*e+34*l*l+64*l*m+760*m*m))==0
 assert red(F-(25*D*D-8*l*l+82*l*m-20*m*m))==0
 assert red(G-(25*t*D*l-22*l*l+88*l*m+120*m*m))==0
 assert red(H-(50*t*D*m-l*l-46*l*m+160*m*m))==0
 fp=red((F-8*H)/25);gp=red((G-22*H)/25);assert red(gp-2*fp-(l-4*m-t*D)*(t*D+8*m))==0
 assert red((F-8*H).subs(D,0)-50*m*(9*l-26*m))==0
 assert red((G-22*H).subs(D,0)-100*m*(11*l-34*m))==0
 assert s.det(s.Matrix([[9,-26],[11,-34]]))==-20
 Q=20*m*m+2*t*m+1;L=l-4*m-t;assert red(fp.subs({D:1,l:4*m+t})-Q)==0
 assert red(R.subs({D:1,l:4*m+t})-78*Q-15*(5*e*e+1+12*t*m))==0
 # The old branch has Q=0 and 5e²+1+12tm=0.
 GB=s.groebner([t*t-2,Q,5*e*e+1+12*t*m],e,m,t,domain=s.QQ)
 assert all(GB.reduce(s.expand(q.subs({D:1,l:4*m+t})))[1]==0 for q in qq)
 assert red(fp.subs({D:1,m:-t/8})-(s.Rational(27,8)-9*t*l/4))==0
 assert red(R.subs({D:1,m:-t/8,l:3*t/4})-75*(e*e+1))==0
 print('PASS T2_FOUR_ORIGINAL_B_WITNESSES_AND_EXACT_SIX_POINT_BRANCH_GEOMETRY',flush=True)
 return {'original_B_witnesses':4,'B_points_old':4,'B_points_extra':2,'D_zero_forces_B_zero':True,'exact_factored_branch':'(lambda-4mu-tD)(tD+8mu)=0'}

def verify_extra_AD(ROOT,literal):
 start=time.monotonic();K=s.QQ.algebraic_field(s.I,s.sqrt(2));ii=K.from_sympy(s.I);tt=K.from_sympy(s.sqrt(2));theta=K.from_sympy(K.ext.as_expr());t=s.Symbol('t');data=json.loads((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());remaining=[0,3,4,5,6,7,10,11];loc={j:k for k,j in enumerate(remaining)};zero=(0,)*8

 def add(a,b):
  out=dict(a)
  for m,c in b.items():
   cc=out.get(m,K.zero)+c
   if cc:out[m]=cc
   elif m in out:del out[m]
  return out
 def scale(a,c):return {m:v*c for m,v in a.items()if v*c}
 def mul(a,b):
  out={}
  for ma,ca in a.items():
   for mb,cb in b.items():
    m=tuple(x+y for x,y in zip(ma,mb));cc=out.get(m,K.zero)+ca*cb
    if cc:out[m]=cc
    elif m in out:del out[m]
  return out
 values={j:{tuple(int(k==loc[j])for k in range(8)):K.one}for j in remaining};Bv={1:(K.one-ii)/4,2:3*tt/4,8:(K.one+3*ii)/8,9:-tt/8};values.update({j:{zero:c}for j,c in Bv.items()});C=[[{}for j in range(12)]for i in range(12)]
 def param(co):return sum((K.convert(a)*tt**int(m[0])for m,a in s.Poly(s.sympify(co,locals={'t':t}),t,domain=s.QQ).terms()),K.zero)
 for row,(i,j)in zip(data['kernel_record']['kernel'],PAIRS):
  q={}
  for k,co in enumerate(row):
   a=param(co)
   if a:q=add(q,scale(values[k],a))
  C[i][j]=q;C[j][i]=scale(q,-K.one)
 @lru_cache(None)
 def pf(ix):
  if not ix:return {zero:K.one}
  if len(ix)==2:return C[ix[0]][ix[1]]
  out={}
  for j in range(1,len(ix)):out=add(out,scale(mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),K.convert(-1 if j%2==0 else 1)))
  return out

 P=pf(tuple(range(6)))
 for key,block in [('A',[0,4,7,11]),('D',[3,5,6,10])]:
  j=literal[key];assert j[key+'_indices']==block
  sources=[pf(tuple(ix))for ix in j['original_indices']]
  for h,i in enumerate(block):
   answer={}
   for index,co in j['witnesses_theta_descending_coefficients'][h]:
    scalar=sum((K.convert(s.Rational(c))*theta**(len(co)-1-k)for k,c in enumerate(co)),K.zero);answer=add(answer,scale(sources[index],scalar))
   assert answer==mul(P,values[i]),('Original P times zero-coordinate identity',i)
 print('PASS T2_EXTRA_B_ALL_EIGHT_ORIGINAL_P_TIMES_AD_IDENTITIES',flush=True)
 return {'original_P_times_AD_necessary_identities':8,'field':'QQ(i,sqrt2)','other_extra_B_root':'coefficient conjugation i -> -i'}

def verify_extra_growth(ROOT):
 start=time.monotonic();K=s.QQ.algebraic_field(s.I,s.sqrt(2));ii=K.from_sympy(s.I);tt=K.from_sympy(s.sqrt(2));theta=K.from_sympy(K.ext.as_expr());assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(2)))==0
 data=json.loads((ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_text());t=s.Symbol('t');p=1009;tp=439;im=469;tm=(im+tp)%p
 def sample(co):
  out=0
  for a in co.to_list():out=(out*tm+int(a.numerator)*pow(int(a.denominator),-1,p))%p
  return out
 assert sample(ii)==im and sample(tt)==tp
 def param(expr):return sum((K.from_sympy(c)*tt**int(m[0])for m,c in s.Poly(expr,t,domain=s.QQ_I).terms()),K.zero)
 N=[[param(s.sympify(c,locals={'t':t}))for c in row]for row in data['kernel_record']['kernel']];a,b,c,d=Y;frame=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+t*b*c]],*[s.I*q for q in WEDGES]);Fr=[[(j,param(co))for j,co in enumerate(row)if co]for row in frame.tolist()];weights=[0,2,2,1]
 def weight(word,degree):
  out=0
  for j in range(degree):out+=weights[word%4];word//=4
  return out%3
 results=[]
 for rr in [ii,-ii]:
  v=[K.zero]*12;v[1]=(K.one-rr)/4;v[2]=3*tt/4;v[8]=(K.one+3*rr)/8;v[9]=-tt/8;assert 3*v[1]+2*v[8]==K.one
  C=[[K.zero]*12 for j in range(12)]
  for row,(i,j)in zip(N,PAIRS):C[i][j]=sum((a*b for a,b in zip(row,v)),K.zero);C[j][i]=-C[i][j]
  @lru_cache(None)
  def pf(ix):
   if not ix:return K.one
   return sum((C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),K.zero)
  P=pf(tuple(range(6)));assert P
  for i,j in itertools.combinations(range(6,12),2):assert not pf(tuple(range(6))+(i,j))
  w=[sum((a*C[i][j]*b for i,a in Fr[row]for j,b in Fr[col]),K.zero)for row in range(16)for col in range(16)]
  assert all(w[RIGHT[j]]+ii*w[j]==K.zero for j in range(256));E,rank=nmod_mat([[sample(w[16*i+j])for j in range(16)]for i in range(16)],p).rref();assert rank==6;cols=[next(j for j in range(16)if E[k,j])for k in range(rank)];rel=[[w[16*i+j]for i in range(16)]for j in cols]
  assert nmod_mat([[sample(w[64*i+j])for j in range(64)]for i in range(4)],p).rank()==4
  for row in rel:assert len({weight(j,2)for j,co in enumerate(row)if co})==1
  regular={}
  def reg(co):
   key=tuple(str(a)for a in co.to_list())
   if key not in regular:
    out=[]
    for e in range(4):
     q=co*theta**e;vec=[fmpq(0)]*4
     for k,a in enumerate(reversed(q.to_list())):vec[k]=fmpq(int(a.numerator),int(a.denominator))
     out.append(vec)
    regular[key]=out
   return regular[key]
  H=[1,4,10];ranks=[]
  for degree in [3,4]:
   blocks=[[j for j in range(4**degree)if weight(j,degree)==c]for c in range(3)];lookup=[{word:j for j,word in enumerate(block)}for block in blocks];rows=[[],[],[]]
   for pos in range(degree-1):
    for left in range(4**pos):
     for right in range(4**(degree-pos-2)):
      for q in rel:
       entries=[((left*16+word)*4**(degree-pos-2)+right,reg(co))for word,co in enumerate(q)if co];char=weight(entries[0][0],degree);assert all(weight(word,degree)==char for word,co in entries)
       for e in range(4):
        row=[fmpq(0)]*(4*len(blocks[char]))
        for word,vec in entries:
         for k,a in enumerate(vec[e]):row[4*lookup[char][word]+k]=a
        rows[char].append(row)
   rranks=[]
   for char in range(3):
    mat=fmpq_mat(rows[char]);rankQQ=mat.rank();assert rankQQ%4==0;rranks.append(rankQQ//4)
   dim=4**degree-sum(rranks);H.append(dim);ranks.append({'degree':degree,'exact_QQ_regular_representation_block_ranks':[4*r for r in rranks],'exact_K_relation_rank':sum(rranks),'dimension':dim});print('EXACT_NUMBERFIELD_MACAULAY_GROWTH',str(K.to_sympy(rr)),degree,dim,'SECONDS',time.monotonic()-start,flush=True)
  assert H==[1,4,10,20,37]
  results.append({'r':str(K.to_sympy(rr)),'parameter':'sqrt2','v':[str(K.to_sympy(a))for a in v],'original_SS_P':str(K.to_sympy(P)),'original_border_pfaffians':15,'original_scalar_cyclic_coefficients':256,'outer_rank':4,'middle_rank':6,'exact_primal_H_through4':H,'ranks':ranks})
 return results

def verify(ROOT):
 path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_exception_T2_witnesses.json.gz';literal=json.loads(gzip.decompress(path.read_bytes()));return {'B':verify_B(ROOT,literal['B']),'extra_AD':verify_extra_AD(ROOT,literal),'extra_growth':verify_extra_growth(ROOT),'literal_witness_input_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
