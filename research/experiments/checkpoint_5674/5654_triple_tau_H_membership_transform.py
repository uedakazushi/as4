from pathlib import Path
import sys,time,json,gzip,math
sys.path.insert(0,'code')
from flint import fmpq,fmpq_poly
st=time.monotonic();old=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_triple_cubic_finite_open_exclusion_witness.json.gz','rt'));reg=json.load(open('work/5652_triple_tau_H_regular_basis.json'))
poly=lambda cs:fmpq_poly([fmpq(c)for c in cs])
D=poly(old['D_coefficients']);H=fmpq_poly([-312,-106,61]);T=[[(poly(v['n']),poly(v['d']))for v in row]for row in reg['row_transform']];U=fmpq_poly([1])
for row in T:
    for n,d in row:U=(U//U.gcd(d))*d
W=[[(U//d)*n for n,d in row]for row in T];newD=D*U;common=newD;NN=[]
for row in old['numerators']:
    a=[poly(cs)for cs in row];new=[sum((a[k]*W[i][k]for k in range(6)),fmpq_poly([]))for i in range(6)]
    for p in new:common=common.gcd(p)
    NN.append(new)
print('TRANSFORM_COMMON_FACTOR',str(common),'H_removed',common.gcd(H).degree(),time.monotonic()-st,flush=True)
newD//=common;NN=[[p//common for p in row]for row in NN]
report={'status':'EXACT_TRANSFORMED_MEMBERSHIP_DENOMINATOR_INVENTORY','D_degree':newD.degree(),'H_denominator_gcd_degree':newD.gcd(H).degree(),'common_cancelled_coefficients':list(map(str,common.coeffs())),'row_transform_denominator_coefficients':list(map(str,U.coeffs())),'denominator_coefficients':list(map(str,newD.coeffs())),'max_numerator_degree':max(p.degree()for row in NN for p in row),'seconds':time.monotonic()-st}
Path('work/5654_triple_tau_H_membership_transform.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['H_denominator_gcd_degree'],report['seconds'],flush=True)
