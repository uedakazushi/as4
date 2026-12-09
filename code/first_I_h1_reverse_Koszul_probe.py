"""Reverse-minor finite Koszul geometry proof on the h1 quadratic curve.

120s/2GiB,one declared point geometry and one old11-ideal table.
"""
import time,json
from first_I_h1_point_geometry_probe import run
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from first_I_reflected_regular_points import archive
from apolar_native_quadratic_filtration import certify


def compute():
    start=time.monotonic()
    B,F,Q,H,T,ii,W,R,points,sample=run()
    lq=lambda c:NativeQuadraticFraction(Q,F(c),F.zero)
    lh=lambda c:NativeQuadraticFraction(H,Q(c),Q.zero)
    wd=[lh(lq(c))for row in W for c in row]
    ref=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json')
    spaces={int(j):[points[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()}
    table={int(j):tuple(v)for j,v in ref['filtration'].items()}
    result=certify(wd,H,sample,1009,spaces,points,table,int(ref['full']),pivot_priority='reverse')
    print('EXACT_H1_ALL11_KOSZUL_FILTER_COLONS_PASS',len(result['pivot_norms']),time.monotonic()-start,flush=True)
    return B,F,Q,H,T,ii,W,R,points,result


if __name__=='__main__':
    compute()
