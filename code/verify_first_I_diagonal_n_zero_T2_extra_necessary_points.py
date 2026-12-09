"""Two exact originalPunit necessary points outside the threeL locus at T2.

120s/2GiB,degree4 numberfield,all originalQ/Pf/cyclic coefficients and
cubic ranks;no AS conclusion from those necessary checks.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_n_zero_T2_new_tensor import run,construct
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_n_zero_T2_extra_necessary_points.json.gz'


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=run();r.pop('seconds');D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));proofs=[]
    for epsilon in[1,-1]:
        g,th,s,im,v,C,R,W,P=construct(epsilon);zero=fmpq_poly([]);par=lambda q:sum((c*(s**int(m[2])%g)for m,c in fmpq_mpoly(q,pc).to_dict().items()if not m[0]and not m[1]),zero)%g;L=[sum(((par(q)*c)%g for q,c in zip(row,v)),zero)%g for row in D['linear_rows']];assert not L[0]and not L[2]and L[1]==s*(1-epsilon*im)/3%g and L[1];proofs.append({'epsilon':epsilon,'threeL_values':[list(map(str,q.coeffs()))for q in L],'middle_linear_nonzero':True,'actual_P':list(map(str,P.coeffs())),'not_on_constructed_K12':True})
    assert all(q['actual_A3_dimension']==20 and q['actual_flattening_ranks']==[4,6,4]for q in r['points']);r.update({'status':'TWO_EXACT_ORIGINAL_T2_PUNIT_NECESSARY_POINTS_OUTSIDE_THREEL_NOT_YET_AS','threeL_obstruction_proofs':proofs,'explicit_formulas':'s^2=2,i^2=-1,epsilon=+/-1:v1=1,v2=3s(1-epsilon*i)/2,v8=-1/2-epsilon*i,v9=-s(1+3epsilon*i)/4,allother topcoordinates0.P=4(1-epsilon*i),L0=L2=0,L1=s(1-epsilon*i)/3!=0.','numberfield':'QQ(theta)/(theta^4-2theta^2+9),s=(5theta-theta^3)/6,i=(theta^3+theta)/6','necessary_scheme_lower_bound':'At least14distinct originalPunitnecessarypoints at n0,T2:the12embeddedconstructedASpoints plus these2outside their3L locus,on eachscalarNakayamasign.','AS_status':'OPEN for these two extra necessarypoints;allnecessary15Q/495Pf,twistedpotential ranks andA3=20 are insufficient to inferAS orKoszul.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in['code/first_I_diagonal_n_zero_T2_new_tensor.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json','certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz']},'limits':['This proves existence of two additional NECESSARY sourcepoints,not AS andnot total sourceexhaustion atT2.','PBW and restricted finitefiltration searches without a positive result give noNONAS conclusion.','The discarded4variable finitequadric-extraction bug is audited separately;this verifier evaluates the full original source directly.']})
    signal.alarm(0);print('PASS two exact T2 original necessary points outside3L;AS remainsOPEN','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(r))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'T2 extra necessarypoints replay mismatch'
