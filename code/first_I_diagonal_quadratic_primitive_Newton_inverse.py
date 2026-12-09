"""Different inverse method: scalar-primitive quartic P before Newton powers.

600s/2GiB,120s stages;unchanged degree100/40000bits/1m products.
"""
import json,signal,time
from first_I_diagonal_quadratic_monogenic_tensor import construct
from first_I_diagonal_quadratic_monogenic_algebra import Element
from first_I_quartic_Newton_inverse import inverse
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,E,h,t,S,U,n,ii,v,C,W,R,P,source=construct();signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));row,scalar=primitive(dict(enumerate(P.values)),B);pp=Element(E,[row[j]for j in range(4)]);assert E(scalar)*pp==P;actual=[max(int(poly.degrees()[j])for c in pp.values for poly in[c.real,c.imag,c.den])for j in range(2)];print('PRIMITIVE_QUARTIC_P','actualdegrees',actual,'seconds',time.monotonic()-start,'products',B.multiplications,flush=True);iv,norm=inverse(E,pp);iv=Element(E,[c/scalar for c in iv.values]);assert P*iv==E.one;report={'status':'EXACT_PRIMITIVE_QUARTIC_NEWTON_P_INVERSE','P_scalar':encode(scalar),'primitive_P': [encode(c)for c in pp.values],'P_inverse':[encode(c)for c in iv.values],'primitive_P_norm':encode(norm),'base_max_degrees':B.max_degrees,'base_products':B.multiplications};(ROOT/'work/first_I_diagonal_quadratic_primitive_Newton_inverse_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);return B,E,h,t,S,U,n,ii,v,C,W,R,P,source,iv,report


if __name__=='__main__':
    start=time.monotonic()
    try:run()
    except Exception as e:(ROOT/'work/first_I_diagonal_quadratic_primitive_Newton_inverse_STOP.json').write_text(json.dumps({'status':'PRIMITIVE_QUARTIC_NEWTON_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
