"""Fresh all-row QQ(q) source regeneration and exact replay of 328+455 polynomial pivots."""
from pathlib import Path
import sys,json,hashlib,time,subprocess,os,struct
from flint import fmpq_poly
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from curve_exact_univariate_M4 import export_curve_M4
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_linear_boundary_reduction';start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
work=ROOT/'work'/'curve_generic_reduction_native';work.mkdir(exist_ok=True);binary=work/'qq_replay';inc=ROOT/'work/native_deps/usr/include';lib=Path('/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/libflint.so.19.0.0');cmd=[os.environ.get('CXX','g++'),'-std=c++17','-O2',str(ROOT/inp['native_source'])]
if inc.exists()and lib.exists():cmd+=['-I'+str(inc),str(lib),'-lgmp','-Wl,-rpath,'+str(lib.parent)]
else:cmd+=['-lflint','-lgmp']
subprocess.run(cmd+['-o',str(binary)],check=True)
# A false membership supported on an entirely new row must be rejected.
x=fmpq_poly([0,1]);sources=[{0:x+1,1:x*x+2},{0:x*x+1,1:x+2}];target={r:(x-1)*sources[0][r]+(x+3)*sources[1][r]for r in [0,1]}
def fixture(path,cols):
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344B,0,2,1))
  for j,col in enumerate(cols):
   f.write(struct.pack('<II',j,len(col)))
   for r,p in col.items():
    ts=[(k,int(c))for k,c in enumerate(p.coeffs())if c];f.write(struct.pack('<QI',r,len(ts)))
    for k,c in ts:
     ss=str(c).encode();f.write(struct.pack('<II',k,len(ss)));f.write(ss)
controls=[]
for name,tc in [('positive',target),('negative',{**target,2:fmpq_poly([1])})]:
 f=work/(name+'.bin');fixture(f,sources+[tc]);prefix=work/name;p=subprocess.run([str(binary),str(f),str(prefix),'5','--discover'],text=True,capture_output=True,check=True);(work/(name+'.txt')).write_text(p.stdout+p.stderr);d=json.loads(Path(str(prefix)+'_report.json').read_text());assert ('ALL_TARGETS_ZERO'in d['status'])==(name=='positive');assert d['target_rows']==([0]if name=='positive'else[1]);controls.append(d)
reports=[]
for name,boundary,key,nt,expected in [('boundary',True,'boundary_pivots',8,328),('full_linears',False,'full_pivots',2,455)]:
 target=None if boundary else json.loads((ROOT/inp['linear_coefficients']).read_text());f=work/(name+'.bin');meta=export_curve_M4(ROOT,inp,f,boundary,target);assert meta['binary_sha256']==inp['expected_'+('boundary'if boundary else'full')+'_binary_sha256'];seq=(ROOT/inp[key]).read_text().splitlines();_,steps=map(int,seq[0].split());pairs=[tuple(map(int,l.split()))for l in seq[1:]];assert steps==expected==len(pairs)and len({a for a,b in pairs})==expected and len({b for a,b in pairs})==expected
 prefix=work/name
 with(work/(name+'.txt')).open('w')as log:p=subprocess.run([str(binary),str(f),str(prefix),'180',str(ROOT/inp[key])],stdout=log,stderr=subprocess.STDOUT,timeout=200)
 assert p.returncode==0;d=json.loads(Path(str(prefix)+'_report.json').read_text());assert d['status']=='ALL_TARGETS_ZERO_EXACT_QQ_RATIONAL_FUNCTION_MEMBERSHIP'and d['exact_QQ_pivots']==expected and d['target_rows']==[0]*nt;reports.append({'name':name,'source_metadata':meta,'replay':d});print('PASS_FRESH_ALL_ROW_QQq_REPLAY',name,expected,d['seconds'],flush=True)
report={'status':'PASS_GENERIC_XY_ONE_NO_PUNIT_BOUNDARY_AND_TWO_MORE_NECESSARY_LINEARS','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'generic_QQ_q_only':True,'reports':reports,'positive_and_new_non_source_row_negative_controls':controls,'boundary_Euler_identity':True,'necessary_integer_linear_forms':['3*q*U1-5*q*U2+U3+18*q*U5+2*q*U6','-4*U1+(q+2)*U2+7*U3-(2*q+8)*U5-4*U6+2*U8'],'U1_U2_coefficient_determinant':'q*(3*q-14)','generic_U8_nonzero':True,'all_closed_claim':False,'audit_status':'pending','novelty_status':'unsearched','full_AS4_classification':False,'seconds':time.monotonic()-start};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
