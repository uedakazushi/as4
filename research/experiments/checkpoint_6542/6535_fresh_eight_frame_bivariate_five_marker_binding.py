from pathlib import Path
import gzip,hashlib,json,subprocess,sys,time
sys.path.insert(0,'code')
from first_I_double_cubic_conditional_marker_exclusion import verify_conditional_marker_exclusion
from first_I_double_cubic_generic_necessity import flint_flags

started=time.monotonic();root=Path.cwd();scratch=root/'work/6535_fresh_eight_frame_bivariate_marker_sources';assert not scratch.exists()
parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_conditional_marker_exclusion.json'))
fresh=verify_conditional_marker_exclusion(root,parent,scratch)
assert fresh['status']=='PASS_CONDITIONAL_GENERIC_DOUBLE_THREE_ADDITIONAL_LINEAR_FOUR_POINT_SET_NON_AS'
work=scratch/'work';stages=[]
def run(command,label,expected=0):
    with(work/(label+'.txt')).open('w')as log:
        p=subprocess.run(list(map(str,command)),cwd=scratch,stdout=log,stderr=subprocess.STDOUT)
    assert p.returncode==expected,(label,p.returncode)
    stages.append({'label':label,'seconds':time.monotonic()-started});print('FRESH_GENERAL_MARKER_STAGE',label,stages[-1]['seconds'],flush=True)
integer=work/'integer_rows'
run(['g++','-O2','-std=c++17','-fopenmp',root/'code/first_I_double_cubic_exact_integer_rows.cpp',*flint_flags(root),'-lz','-o',integer],'compile_checker')
positive=[];negative=[]
for builder,frame,proof in [('6501_general_five_marker_degree4_probe.py','6501_general_five_two_marker_actual_frame','6503_general_five_two_marker_integer_rows'),('6507_general_five_marker_k2_regular_frame.py','6507_general_five_two_marker_actual_frame','6509_general_five_two_marker_integer_rows'),('6514_general_five_marker_on_f_curve_probe.py','6514_general_five_two_marker_actual_frame','6516_general_five_two_marker_integer_rows'),('6517_general_five_marker_on_g_curve_probe.py','6517_general_five_two_marker_actual_frame','6519_general_five_two_marker_integer_rows'),('6520_general_five_marker_on_h_curve_probe.py','6520_general_five_two_marker_actual_frame','6522_general_five_two_marker_integer_rows'),('6523_general_five_marker_on_quadratic_k_probe.py','6523_general_five_two_marker_actual_frame','6525_general_five_two_marker_integer_rows'),('6529_general_five_marker_on_qf_probe.py','6529_general_five_two_marker_actual_frame','6531_general_five_two_marker_integer_rows'),('6505_general_five_marker_alternative_frame.py','6505_general_five_two_marker_actual_frame','6533_general_five_alternative_integer_rows')]:
    (work/builder).write_bytes((root/'work'/builder).read_bytes())
    run([sys.executable,work/builder],builder)
    matrix=work/(frame+'.bin');assert hashlib.sha256(matrix.read_bytes()).hexdigest()==hashlib.sha256((root/'work'/(frame+'.bin')).read_bytes()).hexdigest()
    proposal=work/(proof+'_proposal.txt')
    with proposal.open('w')as f:
        for target in range(2):
            data=json.load(gzip.open(root/'work'/(proof+'.target'+str(target)+'.literal.json.gz'),'rt'))
            assert data['target_key']==100000+target
            for num in data['cleared_residual_source_numerators']:f.write('('+num+')/('+data['common_denominator']+');\n')
    run([integer,matrix,proposal,'work/'+proof,'4'],proof)
    report=json.load(open(work/(proof+'.json')));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(report['source_functions_per_target'],report['targets'],report['all_rows_checked'])==(59,2,70)
    positive.append(report)
    helper='6462_fixed_actual_frame_and_negative.py';(work/helper).write_bytes((root/'work'/helper).read_bytes())
    prefix=proof+'_negative';run([sys.executable,work/helper,'negative',matrix,'work/'+prefix],prefix+'_actual_mutation')
    mutation=json.load(open(work/(prefix+'.json')));assert mutation['all_source_bytes_unchanged']
    run([integer,'work/'+prefix+'.bin',proposal,'work/'+prefix+'_integer','4'],prefix+'_reject',1)
    assert 'ERROR ZZ_GLOBAL_EXACT_IDENTITY_REJECTED target=0 row='+str(mutation['row'])in(work/(prefix+'_reject.txt')).read_text()
    negative.append(mutation)

# Record the exact parameter contents rather than claiming they are units
# on the entire two-parameter coefficient surface.
normalizers={}
for name in ['5906_conditional_six_free_model.json','5936_five_after_quadric_K_model.json']:
    d=json.load(open(work/name));normalizers[name]={'D':d.get('D',d.get('common_D')),'parameter_contents':d.get('parameter_contents',d.get('removed_parameter_contents'))}
r={'status':'PASS_FRESH_ORIGINAL_SOURCES_EIGHT_BIVARIATE_FIVE_MARKER_ALL70_INTEGER_FRAMES_AND_EIGHT_ACTUAL_NEGATIVES_CONDITIONAL_ONLY','fresh_original_source_replay':fresh,'positive_reports':positive,'negative_reports':negative,'parameter_normalizers_not_automatically_units':normalizers,'stages':stages,'seconds':time.monotonic()-started,'scope':'Conditional on the six-space and K; all parameter contents and true integer denominator domains must be made units. No all-closed bivariate cover, full original linear necessity or full classification claimed.'}
Path('work/6535_fresh_eight_frame_bivariate_five_marker_binding.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
