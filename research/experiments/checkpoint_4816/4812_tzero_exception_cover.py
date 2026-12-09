"""Independent exact resultant and finite-cover verification (no source-rank claim)."""
from pathlib import Path
import json,gzip,itertools,concurrent.futures,time,math
from flint import fmpq,fmpz,fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly,fmpq_poly,nmod_mpoly_ctx,nmod_poly,nmod_mat
_MOD_A=None;_MOD_B=None;_MOD_R=None

def _init_modular(A,B,R):
 global _MOD_A,_MOD_B,_MOD_R
 _MOD_A=A;_MOD_B=B;_MOD_R=R

def _check_modular(prime):
 ctx=nmod_mpoly_ctx.get(('s','q'),prime);A=ctx.from_dict({e:c%prime for e,c in _MOD_A.items()});B=ctx.from_dict({e:c%prime for e,c in _MOD_B.items()});assert A.degrees()[1]==B.degrees()[1]==26;R=A.resultant(B,'q');expected=ctx.from_dict({(i,0):c%prime for i,c in enumerate(_MOD_R) if c%prime});assert R==expected,('EXACT_RESULTANT_MODULAR_MISMATCH',prime);return prime

def verify(root,literal):
 st=time.monotonic();parent=json.loads((Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_finite_necessity_exceptions.json').read_text());xy=fmpq_mpoly_ctx.get(('x','y'));H=fmpq_mpoly(parent['plane_factor_H'],xy);sq=fmpq_mpoly_ctx.get(('s','q'));s,q=sq.gens();hd=H.to_dict();minimum=min((int(a)-int(b))//3 for a,b in hd);assert all((a-b)%3==0 for a,b in hd);dd={(int(b),(int(a)-int(b))//3-minimum):c for (a,b),c in hd.items()};ms=min(a for a,b in dd);A=sq.from_dict(dd)//s**ms;degree=int(A.degrees()[1]);B=sq.from_dict({(int(a)+3*int(b),degree-int(b)):c for (a,b),c in A.to_dict().items()});bs=min(a for a,b in B.to_dict());B=B//s**bs;assert str(A)==literal['invariant_pair']['H_invariant'] and str(B)==literal['invariant_pair']['H_reflected_invariant'];assert degree==26 and A.gcd(B).is_constant();assert list(map(int,A.degrees()))==[44,26] and list(map(int,B.degrees()))==[48,26]
 AD={tuple(map(int,e)):int(c.numerator) for e,c in A.to_dict().items()};BD={tuple(map(int,e)):int(c.numerator) for e,c in B.to_dict().items()};assert all(c.denominator==1 for c in list(A.to_dict().values())+list(B.to_dict().values()));LA=sum(map(abs,AD.values()));LB=sum(map(abs,BD.values()));BOUND=LA**26*LB**26;degree_bound=26*(44+48);rec=literal['exact_resultant'];co=list(map(int,rec['coefficients']));R=fmpz_poly(co);assert R.degree()==1582 and max(map(abs,co))<=BOUND and degree_bound==2392;assert str(LA)==rec['bound_L1_A'] and str(LB)==rec['bound_L1_B'] and BOUND.bit_length()==rec['coefficient_absolute_bound_bits']==5742;primes=[int(a['prime']) for a in rec['prime_records']];assert len(primes)==len(set(primes))==96 and all(fmpz(p).is_prime() for p in primes);modulus=math.prod(primes);assert modulus>2*BOUND and modulus.bit_length()==rec['CRT_modulus_bits']==5761
 with concurrent.futures.ProcessPoolExecutor(max_workers=3,initializer=_init_modular,initargs=(AD,BD,co)) as pool:assert set(pool.map(_check_modular,primes))==set(primes)
 factors=literal['factorization']['factors'];product=fmpz_poly([int(literal['factorization']['integer_content'])*int(literal['factorization']['primitive_content'])]);bydegree={}
 for a in factors:
  F=fmpz_poly(list(map(int,a['coefficients'])));assert F.degree()==a['degree'];product*=F**a['multiplicity'];bydegree.setdefault(a['degree'],[]).append(a)
 assert product==R;linear={tuple(a['coefficients']):a['multiplicity'] for a in bydegree[1]};assert linear=={('0','1'):509,('-1','1'):22,('-9','1'):1};assert [(a['degree'],a['multiplicity']) for a in factors if a['degree']>1]==[(60,1),(495,2)];F60=fmpz_poly(list(map(int,bydegree[60][0]['coefficients'])));F495=fmpz_poly(list(map(int,bydegree[495][0]['coefficients'])))
 # Irreducibility uses only incompatible factor degrees at finitely many good reductions.
 irreducible=[]
 for cert in literal['irreducibility_certificates']['records']:
  n=cert['degree'];a=bydegree[n][0];coeff=list(map(int,a['coefficients']));possible=(1<<(n+1))-1
  for rec2 in cert['modular_degree_certificates']:
   p=int(rec2['prime']);assert fmpz(p).is_prime();f=nmod_poly([c%p for c in coeff],p);assert f.degree()==n and f.gcd(f.derivative()).degree()==0;content,fs=f.factor();degrees=sorted(int(g.degree()) for g,e in fs for k in range(int(e)));assert degrees==sorted(rec2['irreducible_reduction_factor_degrees']);sums=1
   for d in degrees:sums|=sums<<d
   possible&=sums
  assert possible==(1|(1<<n));irreducible.append(n)
 assert sorted(irreducible)==[60,495]
 DR=A.resultant(q*q-s**3,'q');d=int(DR.degrees()[0]);dc=[fmpq(0)]*(d+1)
 for e,c in DR.to_dict().items():assert not e[1];dc[int(e[0])]=c
 diag=fmpq_poly(dc);X=fmpq_poly([0,1]);expected=X**41*(X-1)**4*(X-9)*fmpq_poly(list(F60.coeffs()));scale=diag.leading_coefficient()/expected.leading_coefficient();assert scale and diag==scale*expected;assert F495.gcd(F60).degree()==0 and all(F495(i) for i in [0,1,9])
 # A and B retain their degree and nonzero constant over K=QQ[s]/F495.
 for D in [A,B]:
  for k in [0,26]:
   cs={int(e[0]):c for e,c in D.to_dict().items() if e[1]==k};assert cs and max(cs)<495
 # Fixed local presentation, regular at a full split six-point reduction.
 split=literal['split_fiber'];p=split['prime'];ss=split['s'];gf=nmod_poly([int(c)%p for c in F495.coeffs()],p);assert not gf(ss) and gf.derivative()(ss)
 def special(D):
  cc=[0]*27
  for (a,b),c in D.to_dict().items():cc[int(b)]=(cc[int(b)]+int(c.numerator)*pow(int(c.denominator),-1,p)*pow(ss,int(a),p))%p
  return nmod_poly(cc,p)
 a,b=special(A),special(B);assert a.degree()==b.degree()==26;g=a.gcd(b);assert g.degree()==2 and list(map(int,g.coeffs()))==split['q_gcd_coefficients'];qq=nmod_poly([0,1],p);columns=[list(map(int,((b*qq**j)%a).coeffs())) for j in range(26)];M=nmod_mat([[col[i] if i<len(col) else 0 for col in columns] for i in range(26)],p);model=literal['finite_algebra_local_model'];minor=model['multiplication_B_mod_A_positive24_minor'];det=int(nmod_mat([[M[i,j] for j in minor['columns']] for i in minor['rows']],p).det());assert det and det==minor['determinant']==195 and minor['rows']==list(range(2,26));assert g[0] and g.gcd(g.derivative()).degree()==0;points=set()
 for qroot,e in g.roots():
  assert e==1;xr=nmod_poly([-int(qroot),0,0,1],p).roots();assert len(xr)==3
  for xx,e in xr:
   assert e==1;xx=int(xx);yy=ss*pow(xx,-1,p)%p;points.add((int(qroot),xx,yy))
 assert points=={(a['q'],a['x'],a['y']) for a in split['fibers']} and len(points)==6
 return {'exact_original_H_invariants_reconstructed':True,'exact_resultant_degree':1582,'rigorous_determinant_coefficient_bound_bits':5742,'verified_prime_count':96,'CRT_modulus_bits':5761,'exact_factorization':'content*s^509*(s-1)^22*(s-9)*F60*F495^2','QQ_irreducible_factor_degrees':irreducible,'exact_diagonal_resultant':'constant*s^41*(s-1)^4*(s-9)*F60','remaining_offdiagonal_base_field_degree':495,'remaining_etale_cover_degree':6,'remaining_geometric_coefficient_pairs':2970,'full_split_local_Cramer_minor_order':24,'full_split_local_Cramer_minor_value':det,'full_split_prime':p,'full_split_s':ss,'full_source_rank_upper78_proved':False,'allclosed_tzero_threeL_proved':False,'seconds':time.monotonic()-st}

if __name__=='__main__':
 st=time.monotonic();lit=json.loads(gzip.decompress(Path('work/4812_tzero_exception_cover_literal.json.gz').read_bytes()));r=verify(Path('.'),lit);Path('work/4812_exact_exception_cover_verified.json').write_text(json.dumps(r,indent=2)+'\n');print('PASS_EXACT_TZERO_FINITE_EXCEPTION_ETALE_SIX_COVER_OVER_IRREDUCIBLE_DEGREE495',r['seconds'],flush=True)
