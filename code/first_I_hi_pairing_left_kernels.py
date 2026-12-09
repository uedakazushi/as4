#!/usr/bin/env python3
"""Exact bilinear left kernels of the proved hi plane quotient functionals.

120s/2GiB,old coefficient and multiplication gates unchanged.
This tests a new potential intrinsic pairing reduction only.
"""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_hi_fixed_Koszul_data import load
from first_I_hi_native_quotient import encode_field


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,F,Q,R,W,planes,qs,source=load();zero,one=Q.zero,Q.one;total=lambda values:sum(values,zero);reports=[]
    enc=lambda c:[[encode_field(a)for a in v.values]for v in[c.a,c.b]]
    for name,q in qs.items():
        L=[[total(q[k]*R[k][4*a+b]for k in range(6))for b in range(4)]for a in range(4)];right=all(not total(row[j]*v[j]for j in range(4))for row in L for v in planes[name]);left={tag:all(not total(v[i]*L[i][j]for i in range(4))for v in pp for j in range(4))for tag,pp in planes.items()};assert right
        print('HI_QUOTIENT_BILINEAR_LEFT_KERNELS',name,left,'seconds',time.monotonic()-start,flush=True);reports.append({'right_plane':name,'left_kernel_flags_for_all_four_planes':left,'actual_bilinear_matrix':[[enc(c)for c in row]for row in L]})
    signal.alarm(0);return {'status':'HI_QUOTIENT_BILINEAR_LEFT_KERNEL_DISCOVERY','records':reports,'limits':['No second closedAS open is asserted by this probe.']}


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_pairing_left_kernels.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
