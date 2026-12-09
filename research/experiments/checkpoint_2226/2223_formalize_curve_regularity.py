from pathlib import Path
import json
slug='scalar_quarter_two_point_unbalanced_double_curve_regular_family'
W=Path('research_inputs/'+slug+'_witness.json');witness={'quadratic_generation_minors':json.load(open('work/2217_curve_quadratic_generation.json'))};W.write_text(json.dumps(witness,indent=2)+'\n')
setup=Path('work/2209_curve_native_filtration.py').read_text().rsplit('\nresult=certify',1)[0]
setup=setup.replace('from pathlib import Path','from pathlib import Path\nimport hashlib\nimport verify_scalar_quarter_two_point_unbalanced_double_curve_rational_candidates as rat\nROOT=Path(__file__).resolve().parents[1]')
setup=setup.replace("gpoly=K0(z*(z*z-1)*(3*z*z-1)).real", "gpoly=K0(z*(z*z-1)*(3*z*z-1)).real")
basis=Path('work/2213_curve_native_prescribed.py').read_text().rsplit('\nresult=certify',1)[0];basis=basis[basis.index('from apolar_native_quadratic_filtration import Matrix'):]
quad=Path('work/2217_curve_quadratic_generation.py').read_text();quad=quad[quad.index('import itertools'):quad.index('records=[]')]
loop='''
witness_path=ROOT/'research_inputs/scalar_quarter_two_point_unbalanced_double_curve_regular_family_witness.json';quad_records=[]
for record in json.loads(witness_path.read_text())['quadratic_generation_minors']:
 n=record['degree'];rank=record['rank'];width=[1,4,6,4,1][n-1]*4;rows=[]
 for rep in reps[n-2]:
  for relation in R2.data:
   rr=[F.zero]*width
   for word,pc in rep.items():
    for i,j in itertools.product(range(4),repeat=2):
     co=pc*relation[4*i+j]
     if co:
      for k,x in enumerate(coords[n-1].data[4*word+i]):rr[4*k+j]+=co*x
   rows.append(rr)
 M=Matrix(rows,width,F);assert [M.rows,M.cols]==record['shape']
 if n<5:
  Q=mat([[sum((pc*coords[n].data[4*word+j][k]for word,pc in rep.items()),F.zero)for k in range([1,4,6,4,1][n])]for rep in reps[n-1]for j in range(4)], [1,4,6,4,1][n]);assert(M*Q).is_zero()
  prefix=mat([[coords[n-1].data[word//4][k]if j==word%4 else F.zero for k in range([1,4,6,4,1][n-1])for j in range(4)]for word in range(4**n)],width);assert(prefix*Q).equals(coords[n])
 overall=None
 for minor in record['minor_witnesses']:
  rr,cc=minor['rows'],minor['cols'];assert len(rr)==len(cc)==rank and len(set(rr))==len(set(cc))==rank
  dd=det_square(M.extract(rr,cc));assert dd and not dd.b;gg=dd.a;assert gg==K0(s.sympify(minor['minor'],locals={'z':z}));pp=gg.real*gg.real+gg.imag*gg.imag
  while pp.total_degree()>0:
   common=pp.gcd(gpoly)
   if common.total_degree()==0:break
   pp=pp//common
  pp=pp/pp.leading_coefficient();overall=pp if overall is None else overall.gcd(pp)
 assert overall and overall.total_degree()==0
 quad_records.append({'degree':n,'shape':[M.rows,M.cols],'rank':rank,'minor_count':len(record['minor_witnesses']),'stripped_minor_norm_gcd':'1'});print('UNIFORM_ORIGINAL_QUADRATIC_GENERATION_PASS',n,flush=True)
# The sole extra obstruction for this filtration is handled as a genuine nonregular fiber below.
gpoly*=K0(3*z*z-4).real
result=certify(list(WW),F,sample,prime,spaces,points,filtration,9,unit_callback=unit,unit_pivot_search=True,coordinate_data=coordinate_data);norms=result.pop('pivot_norms');result['verified_localized_norm_count']=len(norms)
'''
# Re-use the exact algebraic-field original relations at z²=4/3, no floating point.
exception=Path('work/2221_curve_exception_primal.py').read_text();exception=exception[exception.index("zz=2*s.sqrt(3)/3"):]
# This starts mid assignment on the original setup line; make a clean self-contained section instead.
exception='''
from sympy.polys.matrices import DomainMatrix as DM
from exact_multivariate_hilbert import hilbert
zz=2*s.sqrt(3)/3;tt=zz-zz**3;KA=s.QQ.algebraic_field(s.I,s.sqrt(3));column=s.Matrix([co.subs(z,zz).expand()for co in rat.column]);CX=s.zeros(12)
for co,(j,k)in zip(column,PAIRS):CX[j,k]=co;CX[k,j]=-co
CC=DM.from_Matrix(CX).convert_to(KA);CSS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6))*CSS.inv();frameX=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in [b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+tt*a*b+a*c]],*[s.I*co for co in WEDGES])).convert_to(KA);RX=frameX*T;raw=RX.to_list();primal=[[(i,j,raw[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if raw[4*i+j][k]]for k in range(6)];HP,_=hilbert(primal,KA,4);assert HP==[1,4,10,20,37];print('EXCEPTION_Z_SQUARED_4_OVER_3_ORIGINAL_H4_37_PASS',flush=True)
# z=+-1 has t=0; the fixed-fiber theorem already proves every rank6candidate regular.
fixed_path=ROOT/'certificates/scalar_quarter_two_point_unbalanced_double_curve_zero_complete_certificate.json';fixed=json.loads(fixed_path.read_text());assert fixed['status']=='PASS' and fixed['dual_H']==[1,4,6,4,1,0]
report={'status':'PASS','scope':'ENTIRE explicit rationalfamily; regular exactly z!=0,3z²!=1,3z²!=4. At z²=1 use the alreadyproved full t0classification.',
 'quadratic_generation':quad_records,'quadratic_generation_witness':str(witness_path.relative_to(ROOT)),'quadratic_generation_witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),'uniform_apolar_Koszul_filtration':result,'filtration_localization':'z*(z²-1)*(3z²-1)*(3z²-4)','fixed_zero_curve_dependency':str(fixed_path.relative_to(ROOT)),'fixed_zero_curve_dependency_sha256':hashlib.sha256(fixed_path.read_bytes()).hexdigest(),'excluded_z_squared_4_over_3_original_H':HP,
 'regularity_argument':'Originalquadraticdual equalsfiniteapolarFrobeniusalgebra via exactoriginalgeneration ranks20/15/4,eachwithglobalminor-normgcd1.Prescribedglobalapolarbases plus allnineidealcolons withlocalizedunitnorms proveKoszul.Apolarperfectpairings andKoszuldualitygiveAS4/HS4.z²1fromcompletefixedfiber.z²4/3hasH4=37,not35,overallalgebraicembeddings.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Candidatecoverage/fullisomorphismsareseparatecertificates.','Otherglobalstrataandindependentauditsremainopen.']}
(ROOT/'certificates/scalar_quarter_two_point_unbalanced_double_curve_regular_family_certificate.json').write_text(json.dumps(report,indent=2)+'\\n');print('PASS WHOLE_RATIONAL_CURVE_AS4_EXACTLY_Z2_NOT_0_1OVER3_4OVER3',flush=True)
'''
Path('code/verify_'+slug+'.py').write_text('"""All-parameter AS regularity and its genuine exceptional fiber for the rational curve."""\n'+setup+'\n'+basis+'\n'+quad+'\n'+loop+'\n'+exception)
