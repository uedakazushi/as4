from pathlib import Path
import json,gzip,hashlib
ip='scalar_quarter_two_point_balanced_nondeg_binary_denominator_pole_data.json.gz';literal={'scope':'EntireclosedA0bothD1andmu1charts:originalnewBquad/ADwitnesses/finitecandidatecoefficients/exactspacescolons. DiscoverybyLaurentlimitsnotproofpremise.','new_B_quad':json.loads(gzip.decompress(Path('work/2469_binary_A0_new_quad_exact_witness.json.gz').read_bytes())),'limits':json.loads(Path('work/2471_binary_A0_exact_gauge_limits.json').read_text()),'AD':json.loads(gzip.decompress(Path('work/2472_binary_A0_exact_AD_necessities.json.gz').read_bytes())),'flags':json.loads(gzip.decompress(Path('work/2475_binary_A0_exact_flags.json.gz').read_bytes())),'original_kernel_input_sha256':hashlib.sha256(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json').read_bytes()).hexdigest()};assert literal['AD']['status']=='PASS'and literal['flags']['status']=='PASS';Path('research_inputs/'+ip).write_bytes(gzip.compress(json.dumps(literal,separators=(',',':')).encode(),9,mtime=0))
helper=Path('code/scalar_quarter_binary_K0_exact_necessities.py').read_text();helper=helper.replace('K=s.QQ.algebraic_field(s.sqrt(209),s.I*s.sqrt(86))','K=s.QQ.algebraic_field(s.sqrt(13),s.sqrt(37))').replace('tt=K.from_sympy((3*s.sqrt(209)+2*s.I*s.sqrt(86))/25);eta0=K.from_sympy((-33*s.sqrt(209)+378*s.I*s.sqrt(86))/625);','tt=K.from_sympy((s.sqrt(37)+s.sqrt(13))/2);').replace("[c for c in limits['results']if c['F_limits_all_removable']]","limits['cases']").replace("[r for r in limits['results']if r['F_limits_all_removable']]","limits['cases']")
# Replace both branch setup lines, which differ only in decoder naming.
for decoder in ['decodeK','dk']:
 needle=" sign=record['eta_sign'];";i=helper.index(needle);end=helper.index(' def decode(co):',i);helper=helper[:i]+f" sign=record['chart'];S={decoder}(record['r_square']);quad=True;E=NativeQuadraticFunctionField(Adapter(),S);rr=E.generator\n"+helper[end:]
helper=helper.replace("record['F_limits']","record['F']").replace("record['G_values']","record['G']");old="values.update({1:{zero:(E.one-rr)/4},2:{zero:E(lam)},8:{zero:(E.one+3*rr)/8},9:{zero:E(mu)}})";assert old in helper;helper=helper.replace(old,"values.update({int(j):{zero:decode(c)}for j,c in record['B'].items()})");old="Bv={1:(E.one-rr)/4,2:E(lam),8:(E.one+3*rr)/8,9:E(mu)}";assert old in helper;helper=helper.replace(old,"Bv={int(j):decode(c)for j,c in record['B'].items()}");old="assert 3*jv[1]+2*jv[8]==KA.one and jv[9]==KA(E(mu))and-jv[1]+2*jv[8]==KA(-rr)";assert old in helper;helper=helper.replace(old,"assert 3*jv[1]+2*jv[8]==(KA.one if sign=='D1'else KA.zero)and jv[9]==KA(Bv[9])and-jv[1]+2*jv[8]==KA(-rr)").replace('prime=1129;tm=225;rm=90',"prime=1481;tm=1383;rm=173 if sign=='D1'else 238").replace('K0','A0').replace('eta_sign','chart')
bverify=r'''
def verify_B(ROOT,literal):
 from scalar_quarter_native_pfaffians import native_pfaffians
 from flint import fmpq
 ip=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json';family=json.loads(ip.read_text());t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in family['kernel_record']['kernel']]);native=native_pfaffians(N,(t,),());cx=native['context'];v=cx.gens();powercache={e:{e:fmpq(1)}for e in range(4)}
 def powers(e):
  if e not in powercache:
   out={}
   for k,c in powers(e-2).items():out[k]=out.get(k,fmpq(0))+25*c
   for k,c in powers(e-4).items():out[k]=out.get(k,fmpq(0))-36*c
   powercache[e]={k:c for k,c in out.items()if c}
  return powercache[e]
 def reduceA(q):
  out={}
  for m,c in q.to_dict().items():
   for e,a in powers(int(m[12])).items():
    mon=m[:12]+(e,);out[mon]=out.get(mon,fmpq(0))+c*a
  return cx.from_dict({m:c for m,c in out.items()if c})
 saved=literal['new_B_quad'];sources=[]
 for meta in saved['source_metadata']:
  q=native['pfaffian'](tuple(meta['pfaffian_indices']))*v[meta['top_multiplier']]*v[12]**meta['parameter_power'];sources.append(reduceA(q)/fmpq(meta['QQ_normalization']))
 T=v[12]**2;D=3*v[1]+2*v[8];ell=2*v[8]-v[1];mu=v[9];B=T*T-23*T+40;quad=reduceA(B*ell**2+4*(T-4)*(T-8)*mu**2-(T-4)**3*D**2/4);target=reduceA(native['SS']*quad);answer=sum((sources[j]*fmpq(c)for j,c in saved['witness']),cx.constant(0));assert answer==target
 # Exact finite-chart formulas and units, independent of their discovery.
 T=s.Symbol('T');A=T*T-25*T+36;B=T*T-23*T+40;C=(T-1)*(T*T-20*T+28);mod=s.Poly(A,T)
 def red(q):
  num,den=s.cancel(q).as_numer_denom();return(s.Poly(num,T)*s.invert(s.Poly(den,T),mod)).rem(mod).as_expr()
 m=(29-17*T)/1440;assert red(8*T*B*m+C)==0
 assert red(((T-4)**3/4-4*(T-4)*(T-8)*T*m*m)/B-(T-97)/180)==0
 assert red(-4*(T-4)*(T-8)/B+2*(T+12)/3)==0
 for unit in [T,T-2,T-4,B,C,T-97,T+12]:assert s.gcd(s.Poly(unit,T),mod).degree()==0
 print('PASS A0_NEW_ORIGINAL_B_QUAD_WITHOUT_A_MULTIPLIER_AND_BOTH_CHART_GEOMETRY',flush=True)
 return {'new_original_P_times_B_quad_identity':1,'A_multiplier':False,'D1_B_points':2,'D0_mu1_B_points':2,'D1_mu':'t(29−17T)/1440','D1_r_square':'(T−97)/180','mu1_r_square':'−2(T+12)/3'}
'''
helper+=bverify;helper=helper.replace('\n def decode(co):','\n  def decode(co):');Path('code/scalar_quarter_binary_A0_exact_necessities.py').write_text(helper)
source=Path('work/2475_binary_A0_exact_flags.py').read_text();header=source[:source.index('def series_class(E):')];header=header.replace("start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'","ROOT=Path(__file__).resolve().parents[1]\nstart=time.monotonic();ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py')");pos=header.index('pd=json.loads');header=header[:pos]+"literal_path=ROOT/'research_inputs/"+ip+"';literal=json.loads(gzip.decompress(literal_path.read_bytes()))\nfrom scalar_quarter_binary_A0_exact_necessities import verify_B,verify_AD,verify_cover\nnecessary_report={'B':verify_B(ROOT,literal),'AD':verify_AD(ROOT,literal),'cover':verify_cover(ns,ROOT,literal)}\n"+header[pos:];header=header.replace("Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz')","(ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz')").replace("json.loads(Path('work/2471_binary_A0_exact_gauge_limits.json').read_text())","literal['limits']")
body=source[source.index('results=[]'):source.index(' KL=series_class(G);')];body+=r'''
 saved=next(c for c in literal['flags']['cases']if c['chart']==chart);kappa=K.from_sympy(K.ext.as_expr())
 def kc(co):return sum((K.convert(s.Rational(c))*kappa**(len(co)-1-j)for j,c in enumerate(co)),K.zero)
 def rc(co):return NativeQuadraticFraction(R,kc(co[0]),kc(co[1]))
 def gc(co):return NativeQuadraticFraction(G,rc(co[0]),rc(co[1]))
 lead=gc(saved['aux_leading']);assert lead.norm().norm();Q=NativeQuadraticFunctionField(G,lead)
 def qc(co):return NativeQuadraticFraction(Q,gc(co[0]),gc(co[1]))
 def liftQ(co):return NativeQuadraticFraction(Q,co,G.zero)
 points=[[qc(c)for c in row]for row in saved['points']];spaces={int(j):[[qc(c)for c in row]for row in rows]for j,rows in saved['spaces'].items()};table={int(j):tuple(v)for j,v in saved['table'].items()};wq=list(map(liftQ,wd));assert wd==list(map(gc,saved['wd']))
 assert points[:2]==[[Q.zero,Q.one,liftQ(liftR(ff)*(-G(tt)+deltaG)/2),Q.zero],[Q.zero,Q.one,liftQ(liftR(ff)*(-G(tt)-deltaG)/2),Q.zero]]
 prime,im,m13,m37,kk,rm,dm,tm=saved['embedding'];assert s.isprime(prime)and im*im%prime==prime-1 and m13*m13%prime==13 and m37*m37%prime==37
 def sampleK(co):
  out=0
  for a in co.to_list():out=(out*kk+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
 def sampleR(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime
 def sampleG(co):return(sampleR(co.a)+dm*sampleR(co.b))%prime
 def sample(co):return(sampleG(co.a)+tm*sampleG(co.b))%prime
 assert rm*rm%prime==sampleK(S)and dm*dm%prime==sampleR(G.square)and tm*tm%prime==sampleG(lead)
 def unit(nn):assert nn.norm().norm()
 fil=certify(wq,Q,sample,prime,spaces,points,table,int(pd['full']),unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197 and all(nn.norm().norm()for nn in norms)
 results.append({'chart':chart,'status':'PASS','normalization':'D=1'if chart=='D1'else'D=0,mu=1','verified_nonzero_pivot_norms':197,'filtration':fil,'original_GL_coefficients':256,'auxiliary_leading_Laurent_valuation':saved['aux_Laurent_valuation'],'embedding_for_pivots_only':saved['embedding']});print('PASS A0_EXACT_FINITE_KOSZUL_FLAG',chart,'SECONDS',time.monotonic()-start,flush=True)
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_denominator_pole_complete'
necessary_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json';necessary=json.loads(necessary_path.read_text());assert necessary['status']=='PASS'
necessary_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz';assert hashlib.sha256(necessary_input.read_bytes()).hexdigest()==necessary['input_sha256']
assert len(results)==2 and len(necessary_report['cover'])==2
report={'status':'PASS','scope':'ENTIRE closed A=T²−25T+36=0 binary projection fibers: exactly12 normalized rank6 P-unit scalar-cyclic tops per fixedt, ALL AS4/HS4, TWO full classes per Nakayama sign, full gradedAutGm. Six tops in D1, six in D0 normalizedmu1; both charts necessary. Not global classification.','T_values':'(25±√481)/2','Y_values':'±(9T−12)','normalized_closed_candidates_per_fixed_t':12,'AS_classes_per_fixed_t_and_sign':2,'full_graded_Aut':'Gm','original_necessities_and_cover':necessary_report,'finite_flags':results,'input_sha256':hashlib.sha256(literal_path.read_bytes()).hexdigest(),'AS_recognition':'Actual scalar-cyclic apolar finite Koszul filtration => E quadratic=A! => original AS4/HS4. No finiteHshortcut.','normalization_transition':'D0chartmu1 usesnewU=d*oldZ,Gnew=d²Gold,fnew=d³fold,Wtilde_new=d³G(1/d)^4Wtilde_old,dualpointweightsd^[0,−1,2,1]. Exactliteralspacesandallcolonsverifiedwithoutseriespremise.','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','input_dependencies':{name:hashlib.sha256((ROOT/'research_inputs'/name).read_bytes()).hexdigest()for name in ['scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json','scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz']},'limitations':['Highdegree generic pivotnorm factors are not yet classified; no allclosedbinaryclaim.','General xa²+yac corrections and other globalstrata/coverage/audits remain open.','Only graded automorphism groups.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_CLOSED_A0_BINARY_TWELVE_AS_TWO_CLASSES',time.monotonic()-start,flush=True)
''';Path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_denominator_pole_complete.py').write_text(header+body)
