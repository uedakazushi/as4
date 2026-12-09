from pathlib import Path
import json
slug='scalar_quarter_two_point_balanced_nondeg_form_I_discriminant_constructed_non_AS'
s=Path('work/4501_discriminant_rational_growth.py').read_text();begin=s.index('st=time.monotonic();');end=s.index(';K=GaussianMultivariateFunctionField(k);V=',begin)
new='''ROOT=Path(__file__).resolve().parents[1];SLUG="'''+slug+'''";st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
r,k,sv,fv,x,y,t,hh=S.symbols('rr kk v4 v5 x y t hh');D=json.loads((ROOT/inp['family_input']).read_text());R=inp['simple_model'];read=lambda z:S.sympify(z.replace('^','**'));ss=read(R['s']);ff=read(R['f']);rx=k**4+2/k**2;ry=2*k*k+k**-4;hval=k**-4
assert S.cancel(hval**3-ry*hval**2+rx*hval-1)==0
for q in D['quadrics']:assert S.cancel(read(q).subs({hh:hval,y:ry,t:0,sv:ss,fv:ff},simultaneous=True))==0
assert S.cancel(ss-ss.subs(k,-k))!=0 and ff!=0
sub0={hh:hval,x:rx,y:ry,t:0};den=S.factor(read(D['auxiliary_denominator']).subs(sub0,simultaneous=True));aux=[S.cancel(read(z).subs(sub0,simultaneous=True)/den)for z in D['auxiliary_numerators']];VV=[S.Integer(0)]*12;VV[4]=sv;VV[5]=fv;VV[7]=aux[1];VV[9]=aux[2];VV[1]=2*hval*((ry-2*hval)*sv+aux[0]);VV[3]=(ry-2*hval)*sv-2*aux[0];VV[6]=-aux[0];VV[8]=hval*aux[0];VV[11]=S.Integer(1)
for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 cs=[read(z).subs(sub0,simultaneous=True)for z in row];VV[j]=S.cancel(-sum(cs[i]*VV[i]for i in range(12)if i!=j)/cs[j])
Vsp=[S.factor(z.subs({sv:ss,fv:ff},simultaneous=True))for z in VV]
assert Vsp==list(map(read,R['original_coordinates']))
'''
s=s[:begin]+new+s[end+1:];s=s.replace('import sys,json,itertools,functools,time,sympy as S','import sys,json,itertools,functools,time,sympy as S,gzip,hashlib\nfrom flint import fmpq_mpoly\nfrom exact_gaussian_multivariate_function import GaussianMultivariateFraction')
# Move the direct helper import until after the repository code directory is on sys.path.
s=s.replace('from exact_gaussian_multivariate_function import GaussianMultivariateFraction\n','');s=s.replace("from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField","from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction")
cut=s.index('HD,rep=hilbert');s=s[:cut]+'''
lit=json.loads(gzip.decompress((ROOT/inp['growth_coordinates']).read_bytes()));assert len(lit['degree_quotients'])==3
mult={i:{i:K.one}for i in range(4)};dims=[1,4];records=[];negative_control=False
for n,rec in zip(range(2,5),lit['degree_quotients']):
 data={}
 for prefix in range(dims[n-2]):
  for ell,relation in enumerate(rels):
   row={}
   for i,j,coefficient in relation:
    for a,value in mult[4*prefix+i].items():
     key=4*a+j;row[key]=row.get(key,K.zero)+coefficient*value
   data[len(rels)*prefix+ell]={j:v for j,v in row.items()if v}
 assert rec['ncols']==4*dims[n-1];free=rec['free_columns'];width=len(free)
 def value(row):
  a,b,d=row;return GaussianMultivariateFraction(K,fmpq_mpoly(a,K.context),fmpq_mpoly(b,K.context),fmpq_mpoly(d,K.context))
 coord={int(i):{int(j):value(v)for j,v in row.items()}for i,row in rec['coordinates'].items()};assert set(coord)==set(range(rec['ncols']))
 for j,i in enumerate(free):assert coord[i]=={j:K.one}
 for row in data.values():
  acc={}
  for j,v in row.items():
   for a,c in coord[j].items():acc[a]=acc.get(a,K.zero)+v*c
  assert all(not v for v in acc.values()),('ORIGINAL_RELATION_QUOTIENT_MAP_FAILED',n)
  if not negative_control:
   bad=next((j for j in row if coord[j]),None)
   if bad is not None:
    assert any(coord[bad].values());negative_control=True
 mult=coord;dims.append(width);records.append({'degree':n,'surjective_quotient_dimension':width,'all_original_relation_rows_zero':True,'free_coordinate_identity':True});print('PASS_LITERAL_SURJECTIVE_GRADED_QUOTIENT',n,width,time.monotonic()-st,flush=True)
assert dims==[1,4,10,20,37]and negative_control
# Both f signs are related by the actual generator transformation diag(1,-1,1,-1).
chars=[-1,1,-1,1,1,-1,1,-1,1,-1,-1,1];assert all(S.cancel(v.subs(k,-k))==S.cancel(v.subs(k,-k))for v in Vsp)
# This normalized sign vector follows from the literal family coordinates.
for v,raw,ch in zip(Vsp,VV,chars):assert S.cancel(raw.subs({sv:ss,fv:-ff},simultaneous=True)-ch*v)==0
report={'status':'PASS_GENERIC_DISCRIMINANT_ALL_CONSTRUCTED_POINTS_NON_AS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'simple_branch_Punit_geometric_points':4,'all_original_border_Pfaffians_zero':True,'simple_branch_A4_lower_bound':37,'surjective_quotient_dimensions':dims,'growth_quotient_records':records,'negative_coordinate_control_rejected':negative_control,'rationalization':'r=k²; k and -k give distinct s; g flips nonzero f','double_branch_line_Pzero_argument_required':True,'original_ambient_exhaustion_asserted':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
s=s.replace("sys.path.insert(0,'code')","sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))")
Path('code/verify_'+slug+'.py').write_text(s)
# Prepare the input without adopting a partial coordinate-map file.
R=json.load(open('work/4501_discriminant_rational_growth.json'));inp={'scope':'Geometricgeneric cubic-discriminant curve t0,x=r²+2/r,y=2r+r^-2: entire prior constructed cubic/conic family has no target AS points; original ambient exhaustion NOT asserted.','family_input':'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','family_proof':'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_GENERIC_THREE_PARAMETER_AS_FAMILY.tex','gaussian_helper':'code/exact_gaussian_multivariate_function.py','growth_coordinates':'research_inputs/'+slug+'_growth_coordinates.json.gz','simple_model':{k:R[k]for k in ['s','f','original_coordinates']},'pinned_paths':['family_input','family_proof','gaussian_helper','growth_coordinates']};Path('work/4514_discriminant_proposed_input.json').write_text(json.dumps(inp,indent=2)+'\n');print('PREPARED_PROPOSED_VERIFIER_NO_PARTIAL_MAP_ADOPTED')
