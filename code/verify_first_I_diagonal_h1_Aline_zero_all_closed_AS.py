"""All closed Aline-zero h1 four-point AS theorem: actual norms and Bezout.

600s/2GiB,120s stages,all native coefficient/scalar caps retained.
"""
import argparse,hashlib,json,signal,time
from flint import fmpq,fmpq_poly
from first_I_diagonal_h1_Aline_zero_two_quadratic_models import compute as geometry
from first_I_diagonal_h1_Aline_zero_chart_norm_discovery import run as chart
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_h1_Aline_zero_all_closed_AS.json.gz'
ARITH='certificates/first_I_diagonal_h1_Aline_zero_T2_arithmetic_AS.json.gz'


def compute():
    start=time.monotonic();geo=geometry();records=[];x=fmpq_poly([0,1]);allowed=x*(x*x-4)*(x*x-8)
    for mode in['infinity','finite']:
        rr=[chart(mode,j)for j in[0,1]];ds=[fmpq_poly([fmpq(c)for c in r['D']])for r in rr];g,u,v=ds[0].xgcd(ds[1]);lc=g.leading_coefficient();g,u,v=[p/lc for p in[g,u,v]];assert u*ds[0]+v*ds[1]==g;want=allowed*(x*x-2)if mode=='infinity'else allowed;assert g==want
        records.append({'mode':mode,'fresh_two_chart_norms_and_all_original_identities':rr,'positive_Bezout':{'g':list(map(str,g.coeffs())),'u':list(map(str,u.coeffs())),'v':list(map(str,v.coeffs())),'identity':'u*D0+v*D1=g,all rational coefficients checked'},'gcd_degree':g.degree()})
    ar=archive(ARITH);assert ar['status']=='BOTH_ALINE_ZERO_T2_INFINITY_POINTS_KOSZUL_AS4_BY_EXACT_ARITHMETIC_LIFT'
    pins=['code/first_I_diagonal_h1_Aline_zero_projective_probe.py','code/first_I_diagonal_h1_Aline_zero_two_quadratic_models.py','code/first_I_diagonal_h1_Aline_zero_quadratic_tensors.py','code/first_I_diagonal_h1_Aline_zero_chart_Koszul_witnesses.py','code/first_I_diagonal_h1_Aline_zero_chart_norm_discovery.py','code/first_I_primitive_tower_rows.py',ARITH,'certificates/first_I_diagonal_h1_flat_four_cover.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz'];out={'status':'ALL_CLOSED_ALINE_ZERO_H1_FOUR_POINTS_KOSZUL_AS4','domain':'n=7-t^2,t*(t^2-4)*(t^2-8)!=0,char0 algebraicallyclosed','geometry':geo,'norm_chart_covers':records,'remaining_T2_infinity_points':'W=-6,18,S1,F0,n5,t^2=2;both arithmetic AS theorem','both_scalar_Nakayama_signs':True,'all_four_points_distinct_on_domain':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This is all four constructed h1 points on the stated entire curve,not unconditional original-candidate exhaustion there.','t0 is already covered by the retained all-closed tzero theorem.','Remaining marked roots and original coverage outside U109,other forms and globalAS4 remain open.']};signal.alarm(0);print('PASS entire Aline-zero h1 curve all4 closed AS points with exact positive Bezout','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'Aline-zero all-closed AS source replay mismatch'
