"""Exact integer-s candidate solves, retaining all r coefficients.

Each selected constant QQ matrix is at most2m cells. These evaluations
only discover rational weights; a later full QQ[r,s] coefficient replay
is indispensable. Resumed evaluation work carries its elapsed budget.
"""
import argparse,gzip,hashlib,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly
from first_I_reflected_regular_points import ROOT

GUIDE='work/quadratic_parent_rs_partial_s3_rbudget14_lowweight_schur_finite_probe.json'
SOURCE='work/quadratic_parent_rs_unit_congruence_full495_first_complete.json'
OUTPUT='work/quadratic_parent_rs_rational_s_evaluation_candidates.json'

def run(limit=8):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));g=json.load(open(ROOT/GUIDE));src=json.load(open(ROOT/SOURCE));variables=[g['actual_Pf_nshift_tshift_variables'][j]for j in g['source_square_variable_indices']];equations=[(tuple(m),a)for m,a,b in g['source_square_coefficient_equations']];assert all(v[2]==0 for v in variables);N=len(variables);assert N==len(equations)and N*N<=2000000
 pins={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in [GUIDE]};polys=[fmpq_poly([])];matrixids=[];row_cache={};poly_index={};bits=0
 def readrow(i):
  if i not in row_cache:
   rec=src['row_files'][i];raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];data={}
   for m,co in json.loads(gzip.decompress(raw))['actual_unit_normalized_phase_coefficients']:
    rr={}
    for a,b,v in co:rr.setdefault(a,{})[b]=fmpq(v)
    data[tuple(m)]=rr
   row_cache[i]=data
  return row_cache[i]
 def getpoly(i,m,a):
  if a<0:return 0
  key=(i,m,a)
  if key not in poly_index:
   pp=readrow(i).get(m,{}).get(a,{})
   if not pp:poly_index[key]=0
   else:
    poly_index[key]=len(polys);polys.append(fmpq_poly([pp.get(j,0)for j in range(max(pp)+1)]))
  return poly_index[key]
 for m,a in equations:matrixids.append([getpoly(i,m,a-shift)for i,shift,unused in variables])
 # Encoded coefficient dictionaries are no longer needed once matrix IDs exist.
 row_cache.clear();poly_index.clear();targetids=[]
 for m,a in equations:
  line=[]
  for index in [0,2]:
   data={tuple(mm):co for mm,co in src['actual_unit_normalized_original_P_L_targets'][index]};pp={b:fmpq(v)for aa,b,v in data.get(m,[])if aa==a}
   if pp:line.append(len(polys));polys.append(fmpq_poly([pp.get(j,0)for j in range(max(pp)+1)]))
   else:line.append(0)
  targetids.append(line)
 # Pin every actual polynomial row used, not a mutable timing metadata file.
 used=sorted({v[0]for v in variables});pins.update({src['row_files'][i]['path']:src['row_files'][i]['sha256']for i in used})
 path=ROOT/OUTPUT;prior=json.load(open(path))if path.exists()else None
 if prior:
  assert prior['pinned_inputs']==pins and prior['variables']==variables and prior['equations']==[[list(m),a]for m,a in equations]
 samples=prior['samples'][:]if prior else[];prefix_seconds=prior['seconds']if prior else 0;bits=prior['maximum_output_bits']if prior else 0;skipped=prior['skipped_singular_points'][:]if prior else[];attempted={rec['s']for rec in samples}|set(skipped);values_order=[3,2]+list(range(4,130));last={}
 def checkpoint():
  last.update(status='EXACT_S_EVALUATIONS_ONLY_NOT_A_POLYNOMIAL_IDENTITY',variables=variables,equations=[[list(m),a]for m,a in equations],matrix_dimension=N,matrix_cells=N*N,samples=samples,skipped_singular_points=skipped,maximum_output_bits=bits,pinned_inputs=pins,seconds=prefix_seconds+time.monotonic()-st)
  path.write_text(json.dumps(last,indent=2)+'\n')
 print('RS_EXACT_S_EVALUATION_INPUT',N,'matrixcells',N*N,'uniqueunivariatepolys',len(polys),'preprocessing_seconds',time.monotonic()-st,'retainedsamples',len(samples),flush=True)
 try:
  for sv in values_order:
   if len(samples)>=limit:break
   if sv in attempted:continue
   assert prefix_seconds+time.monotonic()-st<600;signal.alarm(120);values=[p(sv)for p in polys];A=fmpq_mat([[values[j]for j in row]for row in matrixids]);B=fmpq_mat([[values[j]for j in row]for row in targetids]);solve_st=time.monotonic()
   try:X=A.solve(B,algorithm='dixon')
   except ZeroDivisionError:skipped.append(sv);checkpoint();continue
   record=[]
   for j in range(N):
    row=[]
    for h in range(2):
     c=X[j,h];bits=max(bits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert bits<=40000;row.append(str(c))
    record.append(row)
   samples.append({'s':sv,'actual_candidate_weights':record});checkpoint();print('RS_EXACT_S_EVALUATION',len(samples),'s',sv,'Dixon_seconds',time.monotonic()-solve_st,'maxbits',bits,'total_seconds',last['seconds'],flush=True);assert last['seconds']<600
 finally:signal.alarm(0);checkpoint()
 return last

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--limit',type=int,default=8);a=ap.parse_args();run(a.limit)
