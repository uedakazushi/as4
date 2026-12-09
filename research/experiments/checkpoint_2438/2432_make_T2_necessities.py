from pathlib import Path
import json,gzip
name='scalar_quarter_two_point_balanced_nondeg_binary_exception_T2_witnesses.json.gz'
j={key:json.loads(gzip.decompress(Path('work/'+file).read_bytes()))for key,file in [('B','2423_binary_T2_exact_B_quadratic_space.json.gz'),('A','2428_binary_T2_extra_B_exact_A_necessity.json.gz'),('D','2429_binary_T2_extra_B_exact_D_necessity.json.gz')]};Path('research_inputs/'+name).write_bytes(gzip.compress(json.dumps(j,separators=(',',':')).encode(),9,mtime=0))
head='''"""Literal characteristic-zero necessities and growth exclusion for the closed T=2 fiber."""
import sys,json,gzip,time,itertools,hashlib
from pathlib import Path
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mat,nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
'''
bverify=r'''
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
 # The old branch has Q=0 and 5e²+1+12tm=0.
 GB=s.groebner([t*t-2,Q,5*e*e+1+12*t*m],e,m,t)
 assert all(GB.reduce(s.expand(q.subs({D:1,l:4*m+t})))[1]==0 for q in qq)
 assert red(fp.subs({D:1,m:-t/8})-(s.Rational(27,8)-9*t*l/4))==0
 assert red(R.subs({D:1,m:-t/8,l:3*t/4})-75*(e*e+1))==0
 print('PASS T2_FOUR_ORIGINAL_B_WITNESSES_AND_EXACT_SIX_POINT_BRANCH_GEOMETRY',flush=True)
 return {'original_B_witnesses':4,'B_points_old':4,'B_points_extra':2,'D_zero_forces_B_zero':True,'exact_factored_branch':'(lambda-4mu-tD)(tD+8mu)=0'}
'''
base=Path('work/2428_binary_T2_extra_B_exact_A_necessity.py').read_text();base=base[base.index('start=time.monotonic();'):base.index('rows=[row(q,e)')];base=base[:base.index('rows=[row(q,e)')]if 'rows=[row(q,e)'in base else base
# Drop coefficient-matrix construction; exact dictionary Pfaffians are enough.
base=base[:base.index('fw=[5,1,0,3,2,4,5,2,1,1,0,3]')]
base=base.replace("Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json')","(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json')")
ad='\ndef verify_extra_AD(ROOT,literal):\n'+''.join(' '+line+'\n'if line else'\n'for line in base.splitlines())+r'''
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
'''
growth=Path('work/2424_binary_T2_extra_B_exact_growth.py').read_text();growth=growth[growth.index('start=time.monotonic();'):growth.index("report={'status'")];growth=growth.replace("Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json')","(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json')");growth='\ndef verify_extra_growth(ROOT):\n'+''.join(' '+line+'\n'if line else'\n'for line in growth.splitlines())+' return results\n'
footer='''
def verify(ROOT):
 path=ROOT/'research_inputs/'''+name+''';literal=json.loads(gzip.decompress(path.read_bytes()));return {'B':verify_B(ROOT,literal['B']),'extra_AD':verify_extra_AD(ROOT,literal),'extra_growth':verify_extra_growth(ROOT),'literal_witness_input_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
'''
# Quote the generated path literal.
footer=footer.replace("path=ROOT/'research_inputs/"+name+";","path=ROOT/'research_inputs/"+name+"';")
Path('code/scalar_quarter_binary_T2_necessities.py').write_text(head+bverify+ad+growth+footer)
