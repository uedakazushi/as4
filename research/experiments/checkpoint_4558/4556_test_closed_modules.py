from pathlib import Path
import sys,json,gzip,time
sys.path.insert(0,'code')
from discriminant_curve_sources import fresh_discriminant_sources
from discriminant_closed_fiber_minors import raw_small_sources,verify_point_profile
from discriminant_closed_small_quotient import verify_small_generic_quotient
from discriminant_closed_quadratic_exception import verify_quadratic_exception
from discriminant_closed_unit_domain import verify_unit_domain
st=time.monotonic();mode=sys.argv[1];data=fresh_discriminant_sources(Path('.'));parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_discriminant_generic_original_complete.json'));small=raw_small_sources(data)
if mode=='small':
 paths=['work/4547_small_comm_vectors/d'+str(j)+'_coordinates.json.gz'for j in range(2,6)];result=verify_small_generic_quotient(small,paths,list(range(495)),json.load(open('work/4554_small_generic_positive_minor_proposals.json')))
elif mode=='quadratic':result=verify_quadratic_exception(data,json.loads(gzip.decompress(Path('work/4549_quadratic_exception_coordinates.json.gz').read_bytes())),json.load(open('work/4549_exact_quadratic_exception.json')))
elif mode=='unit':
 result=verify_unit_domain(data,[parent['coordinates_d'+str(j)]for j in range(2,8)],['work/4526_commutative_vectors/d'+str(j)+'_run0_pivots.txt'for j in range(2,8)],parent['selected_Pf_indices'],json.load(open('work/4542_logged_allclosed_cover_inventory.json'))['all_distinct_factors'])
elif mode=='fibers':
 records=[]
 for rec in json.load(open('work/4546_closed_flatness_profiles.json'))['records']:
  if rec['status']=='KNOWN_EMPTY_AS_STRATUM':continue
  prime,a=rec['prime'],rec['root'];g=rec['factor'];L=None
  if g['coefficients']!=['1','-6','1']:
   L=verify_point_profile(data['Q'],data['Pf'],9,a,prime,7);assert L['dimensions']==[1,9,30,48,29,30,32,34]
   for old,new in zip(rec['large']['degree_minors'],L['degree_minors']):assert all(old[k]==new[k]for k in old)
  R=verify_point_profile(small['Q'],small['Pf'],3,a,prime,5);assert R['dimensions']==[1,3,5,7,4,4]
  for old,new in zip(rec['small']['degree_minors'],R['degree_minors']):assert all(old[k]==new[k]for k in old)
  records.append({'factor':g,'prime':prime,'root':a,'large':L,'small':R});print('PASS_NESTED_POSITIVE_MINOR_DATA_FOR_FORMAL_LOCAL_LIFTS',g['coefficients'],time.monotonic()-st,flush=True)
 result={'status':'PASS_ALL_FINITE_NESTED_POSITIVE_MINOR_CERTIFICATES','records':records}
else:raise ValueError(mode)
result['total_seconds']=time.monotonic()-st;Path('work/4556_'+mode+'_report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],result['total_seconds'],flush=True)
