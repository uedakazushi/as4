"""Fresh all-closed curve exhaustion: unit operations, polynomial minors and fixed-field ranks."""
from pathlib import Path
import sys,json,gzip,hashlib,time,subprocess,os,io,struct,math,concurrent.futures
from flint import fmpq,fmpq_poly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from curve_polynomial_full_M4 import export_polynomial_full_M4
from curve_quartic_quotient_projection import project_quartic_sources
from curve_fixed_algebraic_rank_cover import verify_finite_rank_cover
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_all_closed_complete';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
work=ROOT/'work'/'curve_allclosed_complete';work.mkdir(exist_ok=True);inc=ROOT/'work/native_deps/usr/include';lib=Path('/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0')
def compile_native(key,name):
 binary=work/name;cmd=[os.environ.get('CXX','g++'),'-std=c++17','-O2',str(ROOT/inp[key])]
 if inc.exists()and lib.exists():cmd+=['-I'+str(inc),str(lib),'-lgmp','-Wl,-rpath,'+str(lib.parent)]
 else:cmd+=['-lflint','-lgmp']
 subprocess.run(cmd+['-o',str(binary)],check=True);return binary
operations_binary=compile_native('native_operations','operations');minor_binary=compile_native('native_minor','minor')
def fixture(path,source,nr):
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,len(source),nr))
  for j,col in enumerate(source+[{i:fmpq_poly([1])}for i in range(nr)]):
   f.write(struct.pack('<II',j,len(col)))
   for row,poly in col.items():
    terms=[(e,int(c))for e,c in enumerate(poly.coeffs())if c];f.write(struct.pack('<QI',row,len(terms)))
    for e,c in terms:
     ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
q=fmpq_poly([0,1]);controls=[]
for name,source,nr,ops,expected in [('positive',[{0:q+1}],1,'P 0 0\n',True),('forbidden_pivot',[{0:q+2}],1,'P 0 0\n',False),('Euclidean',[{0:q+2},{0:q+3}],1,'E 1 0 0\nP 1 0\n',True),('same_column_E',[{0:q+2}],1,'E 0 0 0\n',False)]:
 p=work/(name+'.bin');fixture(p,source,nr);op=work/(name+'.ops');op.write_text(ops);prefix=work/name;r=subprocess.run([str(operations_binary),str(p),str(prefix),'10',str(op)],text=True,capture_output=True);(work/(name+'.txt')).write_text(r.stdout+r.stderr);assert (r.returncode==0)==expected,(name,r.stdout,r.stderr);controls.append({'name':name,'correctly_accepted'if expected else'correctly_rejected':True})
# A missing source row must be retained through the supplied target row inventory.
p=work/'missing_row.bin';fixture(p,[{0:q+1}],2);op=work/'missing_row.ops';op.write_text('P 0 0\n');prefix=work/'missing_row';subprocess.run([str(operations_binary),str(p),str(prefix),'10',str(op)],check=True,stdout=subprocess.DEVNULL);r=json.loads(Path(str(prefix)+'_report.json').read_text());assert r['initial_rows']==2 and r['exact_QQ_pivots']==1 and r['status']!='ALL_SOURCE_ROWS_SPLIT_BY_EXACT_D_UNIT_PIVOTS';controls.append({'name':'missing_source_row','correctly_rejected_as_full_surjection':True})
meta=export_polynomial_full_M4(ROOT,inp,work/'full.bin');assert meta['binary_sha256']==inp['expected_full_binary_sha256'];proj=project_quartic_sources(work/'full.bin',work/'projected.bin',inp['basis_monomial_keys']);assert proj['projected_binary_sha256']==inp['expected_projected_binary_sha256']
ops=(ROOT/inp['operations']).read_text().splitlines();assert sum(l.startswith('P ')for l in ops)==163 and sum(l.startswith('E ')for l in ops)==71
prefix=work/'prefix'
with(work/'prefix.txt').open('w')as log:r=subprocess.run([str(operations_binary),str(work/'projected.bin'),str(prefix),'600',str(ROOT/inp['operations'])],stdout=log,stderr=subprocess.STDOUT,timeout=650)
assert r.returncode==0;replay=json.loads(Path(str(prefix)+'_report.json').read_text());assert replay['status']=='EXACT_OPERATION_TRANSCRIPT_COMPLETE' and replay['initial_rows']==202 and replay['exact_QQ_pivots']==163 and replay['euclidean_operations']==71;print('PASS_FRESH_ALL_QQ_UNIT_OPERATIONS',163,71,time.monotonic()-start,flush=True)
f=io.BytesIO(Path(str(prefix)+'_state.bin').read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];assert r32()==0x4153344B;r32();ns,nt=r32(),r32();assert ns==752 and nt==0;cols={};allrows=set()
for _ in range(ns):
 key,n=r32(),r32();col={}
 for _ in range(n):
  row,nn=r64(),r32();dd={};allrows.add(row)
  for _ in range(nn):
   e,ln=r32(),r32();dd[e]=int(f.read(ln))
  col[row]=fmpq_poly([dd.get(e,0)for e in range(max(dd)+1)])
 cols[key]=col
assert not f.read();literal=json.loads(gzip.decompress((ROOT/inp['minor_literals']).read_bytes()));rows=literal['remaining_row_keys'];assert rows==sorted(allrows) and len(rows)==39;rowids={r:i for i,r in enumerate(rows)};D=q*(q+1)*(q+25)*(9*q+1);det_jobs=[];whole=[]
for rec in literal['minors']:
 case=rec['case'];matrix=[]
 for j,lc in enumerate(rec['columns']):
  col=cols[lc['source_key']];h=next(iter(col.values()))
  for z in col.values():
   h=h.gcd(z)
   if h.degree()==0:break
  prim={}
  for row,z in col.items():prim[row],rr=divmod(z,h);assert not rr
  den=math.lcm(*(int(c.denominator)for z in prim.values()for c in z.coeffs()));prim={row:z*den for row,z in prim.items()};h/=den;assert [str(c)for c in h.coeffs()]==rec['removed_scalar_polynomials'][j]
  entries=sorted([[rowids[row],[[e,str(int(c))]for e,c in enumerate(z.coeffs())if c]]for row,z in prim.items()]);assert entries==lc['entries'];matrix.append(entries)
 p=work/('minor_'+str(case)+'.bin')
 with p.open('wb')as g:
  g.write(struct.pack('<IIII',0x4153344B,0,39,0))
  for col,entries in zip(rec['columns'],matrix):
   g.write(struct.pack('<II',col['source_key'],len(entries)))
   for row,terms in entries:
    g.write(struct.pack('<QI',row,len(terms)))
    for e,c in terms:
     ss=c.encode();g.write(struct.pack('<II',e,len(ss)));g.write(ss)
 cert=rec['determinant'];assert cert['status']=='PASS_EXACT_POLYNOMIAL_DETERMINANT_DEGREE_BOUND_AND_INTEGER_INTERPOLATION' and cert['degree_bound']==1496 and cert['integer_determinants_verified']==1497
 det_jobs.append((case,p,cert))
 det=fmpq_poly([fmpq(c)for c in cert['coefficients']]);assert det
 for coeffs in rec['removed_scalar_polynomials']:det*=fmpq_poly([fmpq(c)for c in coeffs])
 while det.degree()>0:
  h=det.gcd(D)
  if h.degree()==0:break
  det,rr=divmod(det,h);assert not rr
 whole.append(det)
def check_minor(job):
 case,p,cert=job;out=work/('minor_'+str(case)+'.json')
 with(work/('minor_'+str(case)+'.txt')).open('w')as log:r=subprocess.run([str(minor_binary),str(p),str(out)],stdout=log,stderr=subprocess.STDOUT,timeout=600)
 assert r.returncode==0;d=json.loads(out.read_text());assert d['status']=='PASS_EXACT_FLINT_FFLU_POLYNOMIAL_DETERMINANT' and d['degree_bound']==cert['degree_bound'] and d['coefficients']==cert['coefficients'];return {'case':case,'determinant_degree':len(d['coefficients'])-1,'fresh_exact_FFLU_equal':True,'pinned_independent_integer_points':1497,'seconds':d['seconds']}
with concurrent.futures.ThreadPoolExecutor(max_workers=2)as executor:det_reports=list(executor.map(check_minor,det_jobs))
print('PASS_BOTH_FRESH_QQ_POLYNOMIAL_MINORS',time.monotonic()-start,flush=True)
g=whole[0].gcd(whole[1]);factor_data=json.loads((ROOT/inp['fixed_factor_data']).read_text());expected=fmpq_poly([fmpq(c)for c in factor_data['polynomial']]);assert g==expected and g.degree()==20 and g.gcd(D).degree()==0;product=fmpq_poly([1])
for rec in factor_data['factors']:product*=fmpq_poly([fmpq(c)for c in rec['coefficients']])**rec['multiplicity']
assert product/product.leading_coefficient()==g/g.leading_coefficient()
fixed=verify_finite_rank_cover(work/'full.bin',factor_data);assert fixed['status'].startswith('PASS') and len(fixed['records'])==10
parents={k:json.loads((ROOT/inp[k]).read_text())for k in inp['pinned_paths']if k.endswith('_certificate')};assert all(d['status'].startswith('PASS')for d in parents.values());assert parents['one_certificate']['classes_per_Nak_sign']==2 and parents['discriminant_certificate']['geometric_points']==6
report={'status':'PASS_ALL_CLOSED_XY_ONE_ORIGINAL_CANDIDATE_COMPLETE_EIGHT_KOSZUL_AS_WITH_DISCRIMINANT_PAIR','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'fresh_full_M4':meta,'projected_M4':proj,'unit_operation_prefix':replay,'operation_negative_controls':controls,'fresh_polynomial_minors':det_reports,'common_bad_polynomial_degree':20,'complete_fixed_factor_rank_checks':fixed,'A4_generated_by_U8_divisible_quartics_all_closed_outside_D':True,'degree_four_implies_affine_length_at_most_eight':True,'D':'q(q+1)(q+25)(9q+1)','q_minus_one':'empty','other_q_outside_discriminant':'eight reduced Koszul AS points','discriminant_q2_plus_34q_plus_1':'length8 with6 geometric Koszul AS points; local lengths2,2,1,1,1,1','classes_per_fixed_projection_Nak_sign':{'q=1':2,'otherwise_nonempty':4},'graded_automorphism_groups':{'off_discriminant':'Gm','discriminant':'two classes Gm times C2 and two classes Gm'},'all_closed_original_candidate_exhaustion':True,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
