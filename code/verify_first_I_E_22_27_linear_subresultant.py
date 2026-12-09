#!/usr/bin/env python3
"""The663-degree mixed cell using31 shifted rows and32 native columns.

Whole600s,native120s,input32/40/512,output1240/20000 and original-equation
24000/40000 gates are retained. No full33-row native Sylvester is built.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context
from first_I_E_linear_subresultant_field import formula_controls,replay_linear_subresultant_field
from verify_first_I_E_kernel_weight_cross_exclusion import reciprocal
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_E_22_27_linear_subresultant.json.gz'


def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_E_22_27_linear_subresultant_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second linear-subresultant cell')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);progress={'status':'BOUNDED_LINEAR_SUBRESULTANT_WIP'}
    try:
        controls=formula_controls();elimination=build(22,27);signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
        H,R=[fmpz_mpoly(s,PC)for s in elimination['equations']];assert [int(H.degrees()[1]),int(R.degrees()[1])]==[16,17]
        main=[fmpz_poly(a['field_polynomial'])for a in elimination['factors']if a['degree']>1];assert len(main)==1 and main[0].degree()==663;g=main[0]
        assert all(fmpz_poly(a['field_polynomial'])in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]for a in elimination['factors']if a['degree']==1)
        progress.update(elimination=elimination,controls=controls);(scratch/'progress.json').write_text(json.dumps(progress,indent=2)+'\n')
        C=Context(scratch);print('LINEAR_SUBRESULTANT_663_NATIVE_BEGIN','seconds',time.monotonic()-start,flush=True)
        field=replay_linear_subresultant_field(H,R,g,scratch/'field663',C,start+600)
        assert field['status']=='ALL_EMBEDDINGS_LINEAR_SUBRESULTANT_INTRINSIC_CUBIC_NON_AS',field['status']
        rg=reciprocal(g);assert g.gcd(rg).degree()==0
        fresh=C.finish();pins=['code/first_I_E_linear_subresultant_field.py','code/first_I_sylvester_cofactors.cpp','code/first_I_E_pair_intersection.py','code/first_I_E_regular_field.py',
          'certificates/first_I_global_AS_coefficient_support.json.gz','certificates/first_I_E_weight_cross_exclusion.json.gz']
        result={'status':'BOTH_ORDERED_22_27_CELLS_ALL1326_DISTINCT_PAIRS_NON_AS_WITH_NATIVE32_LINEAR_SUBRESULTANT',
          'elimination':elimination,'actual_field':field,'independent_formula_controls':controls,'fresh_original_source_and_G6_identities':fresh,
          'reflected_minimal_k_polynomial':list(map(int,rg.coeffs())),'two_k_polynomials_coprime':True,'distinct_coefficient_pairs':1326,
          'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
          'proof_logic':['For degrees16 and17,use the31 shifted rows tau^jH(j0..15) and tau^jR(j0..14),in columns tau^0..tau^31. Adjoin an actual zero last row to obtain a32x32 matrix. Native cofactors of that zero row at columns0/1 are two31x31 determinants.',
            'At every common root,the power vector(1,tau,...,tau31)annihilates all shifted rows. A nonzero first cofactor proves rank31,so the kernel is one-dimensional and tau equals the second cofactor divided by the first. Both ORIGINAL cleared polynomial equations are then checked on all integer coefficients,proving existence and unique tau at every embedding of the irreducible degree663 field.',
            'All original A0/source gates and the three intrinsic cubic lower minors are units in that field. The original positive A0 proof,universal upper9/9/16,all projective ratios and fixedG6 exclusion give NON-AS. Actual generator reflection covers the reverse ordered cell;the two minimal k polynomials are coprime.'],
          'limits':['Only this mixed cell and its reflection are closed by this result. Other mixed cells,critical/critical cells,other charts and fullAS4 remain open.','This is a new smaller linear-subresultant matrix identity;all existing native dimension,time,degree and bit gates are retained.']}
        signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
        print(result['status'],'seconds',time.monotonic()-start,flush=True);return result
    except BaseException as e:
        progress.update(status='BOUNDED_LINEAR_SUBRESULTANT_STOP',error=str(e),seconds=time.monotonic()-start,native_stdout=getattr(e,'stdout',None),native_stderr=getattr(e,'stderr',None))
        (scratch/('stopped_'+str(time.time_ns())+'.json')).write_text(json.dumps(progress,indent=2)+'\n');raise


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'linear-subresultant mixed-cell fixed replay mismatch'
