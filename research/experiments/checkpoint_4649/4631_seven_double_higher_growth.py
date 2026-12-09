from pathlib import Path
import runpy,json,time
ns=runpy.run_path('work/4626_candidate_field_growth.py',run_name='setup');globals().update({k:v for k,v in ns.items() if not k.startswith('__')})
st=time.monotonic();source=fresh_diagonal_sources(Path.cwd());family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));rec=next(r for r in json.load(open('work/4625_reduced_candidate_coordinates.json')) if r['n']=='7');out=[]
for fi in [0,1]:
 K,W,data=simplify(rec,rec['Gaussian_factors'][fi]);rels=relations(rec,K,W,source,family);mult={i:{i:O} for i in range(4)};dims=[1,4];reports=[]
 for degree in range(2,7):
  rows=[]
  for prefix in range(dims[degree-2]):
   for rel in rels:
    row={}
    for i,j,c in rel:
     for a,v in mult[4*prefix+i].items():row[4*a+j]=row.get(4*a+j,Z)+K.mul(c,v)
    rows.append({j:v for j,v in row.items() if v})
  mult,report=exact_quotient(K,rows,4*dims[-1]);dims.append(report['dimension']);reports.append(report);print('SEVEN_DOUBLE_HIGHER_GROWTH',fi,degree,dims[-1],time.monotonic()-st,flush=True)
  if dims[-1]>(degree+1)*(degree+2)*(degree+3)//6:break
 out.append({'n':'7','factor':fi,'field':data,'dimensions':dims,'quotient_reports':reports,'seconds':time.monotonic()-st});Path('work/4631_seven_double_higher_growth.json').write_text(json.dumps(out,indent=2)+'\n')
