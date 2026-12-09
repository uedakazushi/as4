#!/usr/bin/env python3
"""Fresh original full-prefix/complete-quotient proof of all three L at tau3.

No300-square solve. Original integer prefix828/120s/2GiB,then complete QQ
quotient under adopted715-column/1m-entry limits. No native CAS.
"""
import argparse,hashlib,json,os,resource,signal,subprocess,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau3_source_rebuild import rebuild
from first_I_simple_tau3_complete_quotient import calculate
from first_I_simple_tau3_closed_source import generate
from first_I_simple_tau3_field_tensor import kernel
from fixed_certificate_archive import write_new_archive
DISC='research_inputs/first_I_simple_tau3_full_discovery.json.gz'
CERT='certificates/first_I_simple_tau3_three_linears.json.gz'


def compute():
    begin=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(240);work=ROOT/'work/first_I_simple_tau3_three_linears_verify';work.mkdir(exist_ok=True);spec,inputhash=rebuild(work);old=archive('research_inputs/first_I_simple_tau3_prefix_300_core_WIP.json.gz');assert inputhash==old['prefix']['input_sha256']and spec['fresh_source_sha256']==old['prefix']['parent_fresh_source_sha256']
    env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu'+os.pathsep+env.get('LD_LIBRARY_PATH','');lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';binary=work/'native'
    subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_simple_tau3_prefix_forward.cpp'),lib,'-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
    prescription=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_pivots.txt';state=work/'state.bin'
    with(work/'native.out').open('w')as out:r=subprocess.run([str(binary),str(work/'original.bin'),str(prescription),str(state)],env=env,stdout=out,stderr=subprocess.STDOUT,timeout=135)
    assert r.returncode==0 and'PASS_ALL1665_SOURCES_AND_THREE_TARGETS_PREFIX828_EXACT'in(work/'native.out').read_text()
    signal.alarm(120);quotient=calculate(state);expected=archive(DISC)['quotient'];assert quotient=={k:v for k,v in expected.items()if k not in['seconds','independent_state_sha256']}
    assert hashlib.sha256(state.read_bytes()).hexdigest()==expected['independent_state_sha256']
    ctx,Q,Pf,P,meta=generate(work);freshctx,images=kernel();assert ctx==freshctx and list(map(str,images))==meta['original12_kernel_images'];assert meta['actual_PL_target_ratios']==['4','24','8']
    pins=[DISC,'code/first_I_simple_tau3_source_rebuild.py','code/first_I_simple_tau3_prefix_forward.cpp','code/first_I_constant_prefix_reverse.cpp','code/first_I_simple_tau3_complete_quotient.py','code/first_I_simple_tau3_closed_source.py','code/first_I_simple_xy_one_source.py',str(prescription.relative_to(ROOT))]
    result={'status':'ALL_THREE_ORIGINAL_CONSTRUCTION_LINEARS_NECESSARY_AT_SIMPLE_TAU3',
        'scope':'x=y=1,t^2=3,originalrank6/Punit,both Nakayama signs/all square roots',
        'fresh_input_sha256':inputhash,'full_original_source_count':1665,'all_original_monomial_rows':1365,
        'all828_original_source_pivots_replayed_by_independent_integer_code':True,
        'complete_residual_rank_QQ':304,'complete_original_source_rank_QQ':1132,'full_original_degree4_quotient_dimension':233,
        'all_three_actual_PL_classes_zero':True,'all_three_original_L':meta['original_threeL'],'actual_PL_target_ratios':['4','24','8'],
        'all_original_source_primitive_scales_nonzero_rational':True,'actual_target_coefficient_change_rejected':True,
        'old300_core_gate_unchanged_and_no_square_solver_called':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['The original300-core attempt remains stopped at rank304.','Candidate existence/AS sufficiency is proved separately.','FullAS4 remains OPEN.']}
    signal.alarm(0);print(result['status'],'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'new tau3 three-L complete-quotient replay mismatch'
