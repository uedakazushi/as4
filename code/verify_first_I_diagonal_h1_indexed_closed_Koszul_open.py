#!/usr/bin/env python3
"""Fresh/fixed exact two-parameter h1 all-closed Koszul norm open.

600s/2GiB,120s stages,all prior coordinate caps;no expanded norm claim.
"""
import argparse,hashlib,json,signal,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h1_indexed_closed_Koszul_open import compute as original_compute
from first_I_diagonal_h1_finite_filtration_replay import replay
from first_I_diagonal_original_finite_source import selected_minor,conditional_minors
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_h1_indexed_closed_Koszul_open.json.gz'


def compute():
    start=time.monotonic();r=original_compute();signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));r['independent_full_finite_apolar_filtration']=replay(r);signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));one=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');two=archive('certificates/first_I_simple_xy_one_generic_exhaustion.json.gz')['fresh_full_original_necessary_source_and_restricted_dual_quotient'];d1132,*_=selected_minor(1009,2,3,one);d471,b330=conditional_minors(1009,2,3,two);assert d1132 and d471 and b330;r['fresh_original_coverage_minor_witness_at_same_new_point']={'p':1009,'n':2,'t':3,'delta1132':d1132,'delta471':d471,'beta330':b330};r['pinned_inputs'].update({p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in['code/first_I_diagonal_h1_indexed_closed_Koszul_open.py','code/first_I_diagonal_h1_finite_filtration_replay.py','code/first_I_simple_tau2_F9_Koszul_filtration.py','code/verify_first_I_simple_tau2_arithmetic_AS.py','code/first_I_diagonal_original_finite_source.py']});signal.alarm(0);print('PASS fresh indexed two-parameter h1 closed Koszul theorem and independent all11 finite colons','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(r))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'diagonalh1indexedclosedKoszulopenreplaymismatch'
