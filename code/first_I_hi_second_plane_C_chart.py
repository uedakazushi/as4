#!/usr/bin/env python3
"""Alternate projective chart for the second plane generator.

600s/2GiB;unchanged bounded interpolation and native coefficient gates.
"""
import json,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_hi_fixed_Koszul_data import load
from bounded_modular_quartic_division import divide
from first_I_hi_native_quotient import encode_field


def compute():
    start=time.monotonic();B,F,Q,R,W,planes,qs,source=load();signal.alarm(600);a=planes['Q+'][1];out,meta=divide(Q,a[2],[a[0],a[3]]);new=[out[0],Q.zero,Q.one,out[1]];assert all(x*a[2]==y for x,y in zip(new,a));minus=[type(c)(Q,c.a,-c.b)for c in new];oldminus=planes['Q-'][1];assert all(x*oldminus[2]==y for x,y in zip(minus,oldminus))
    enc=lambda c:[[encode_field(a)for a in v.values]for v in[c.a,c.b]];signal.alarm(0);print('HI_SECOND_PLANE_C_CHART_EXACT','seconds',time.monotonic()-start,flush=True);return {'status':'HI_SECOND_PLANE_C_CHART_EXACT','plus_generator':[enc(c)for c in new],'minus_generator':[enc(c)for c in minus],'division_metadata':meta,'both_original_projective_scaling_identities_exact':True,'limits':['New rank and regularity atlas required before any enlarged AS open.']}


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_hi_second_plane_C_chart.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
