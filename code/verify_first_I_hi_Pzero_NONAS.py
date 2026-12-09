#!/usr/bin/env python3
"""Exclude every constructed hi/Pzero point by the original cubic quotient.

600s/2GiB whole;the192x256 rational matrix is reconstructed completely.
An exact full-row reconstruction proves the upper rank;modular rank of
the same rational entries proves the lower rank.No AS sufficiency claim.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mat,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_Pzero_cubic_obstruction import compute as cubic
from first_I_hi_quartic_coefficient_algebra import decode_field
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_Pzero_NONAS.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=cubic();signal.alarm(max(1,int(600-(time.monotonic()-start))));a=r['actual_tensor_and_full_relation_source'];assert a['flattening_ranks']==[4,6,4]and a['actual_symmetric_projection_rank']==5 and a['actual_commutator_dimension']==1
    assert a['both_original_conics_and_main_P_zero_exact']and a['all256_original_cyclic_entries_exact']
    M=fmpq_mat([[fmpq(c)for c in row]for row in r['all_exact_rational_entries']]);RR,rank=M.rref();assert rank==168==r['exact_QQ_rank'];piv=[next(j for j in range(256)if RR[i,j])for i in range(rank)];rowbasis=fmpq_mat([[RR[i,j]for j in range(256)]for i in range(rank)]);coordinates=fmpq_mat([[M[i,j]for j in piv]for i in range(192)]);assert coordinates*rowbasis==M
    lower=None
    for p in[1009,1013,1019]:
        if any(not int(M[i,j].denominator)%p for i in range(192)for j in range(256)):continue
        MM=nmod_mat([[int(M[i,j].numerator)*pow(int(M[i,j].denominator),-1,p)%p for j in range(256)]for i in range(192)],p);rr,rrank=MM.rref()
        if rrank==168:lower={'prime':p,'exact_reduced_matrix_rank':rrank};break
    assert lower
    free=next(j for j in range(256)if j not in piv);bad=fmpq_mat(M);bad[0,free]+=1;assert coordinates*rowbasis!=bad
    assert r['exact_number_field_rank']==42 and r['actual_A3_dimension']==22 and r['NONAS_cubic_obstruction']
    T=sp.Symbol('T');B=GaussianMultivariateFunctionField(T);G=NativeQuadraticFunctionField(B,B(-7));g=G.generator;ii=G(B(sp.I));dec=lambda c:G(decode_field(B,c[0]))+g*G(decode_field(B,c[1]));assert dec(a['S'])==G(B((191+19*sp.I)/218))+g*G(B((-3-10*sp.I)/109));assert dec(a['U'])==G(B((87-364*sp.I)/218))+g*G(B((-17+16*sp.I)/218))
    closed=archive('certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz');assert closed['Pzero_parameter_polynomial']=='T^2-10*T+32'
    pins=['code/first_I_hi_Pzero_actual_tensor.py','code/first_I_hi_Pzero_cubic_obstruction.py','certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz','certificates/first_I_hi_native_quartic_generic_AS.json.gz','certificates/first_I_hi_reflection_generic_classes.json.gz','code/first_I_hi_homogeneous_top_frame.py','code/first_I_h1_homogeneous_top_frame.py']
    report={'status':'ALL_CONSTRUCTED_HI_PZERO_POINTS_NONAS_BY_ACTUAL_A3_DIMENSION22','actual_original_cubic_quotient':r,'full192x256_QQ_row_reconstruction_exact':True,'independent_same_original_entry_modular_lower_rank':lower,'restriction_of_scalars_rank_ratio':4,'all_actual_conic_P_cyclic_and_full_relation_checks_exact':True,'literal_original_cubic_entry_change_rejected':True,'all_closed_scope':'Each of thetwoT roots has exactlyonePzero point onh=i andoneonh=-i.ThetwoT embeddings inQQ(i,sqrt(-7)) and actualJ cover allfourpoints;eachhasA3dimension22,not20,henceNONAS.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['OtherclosedPunit hi points still require AS sufficiency.','No exactisomorphism to the known A_x family is asserted;the tested additive projection identification failed the full relation-space check.','No original candidate exhaustion or fullAS4 completion.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'hiPzeroNONAS replay mismatch'
