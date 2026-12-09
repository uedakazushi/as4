#!/usr/bin/env python3
"""Discovery only: short two-component rational presentations modulo p.

No finite-field rank or interpolant here proves characteristic-zero
membership. The caller's modular_candidate.tsv is deliberately not a
native success certificate.
"""
import json,time
from flint import nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_theta_C2_F38_fq';r=json.loads((scratch/'input.json').read_text());p=r['prime'];G=nmod_poly(r['field_polynomial'],p);d=G.degree();x=nmod_poly([0,1],p)
    l0=nmod_poly(r['ell0'],p);l1=nmod_poly(r['ell1'],p);h,il,t=l1.xgcd(G);assert h.degree()==0;theta=(-l0*il*pow(int(h[0]),-1,p))%G
    lines=(scratch/'native/modular_candidate.tsv').read_text().splitlines();n=len(r['selected_sources']);assert len(lines)==n*d
    ys=[]
    for j in range(n):
        cc=[]
        for i in range(d):
            a,b=lines[j*d+i].split('\t');assert int(a)==j*d+i;cc.append(int(b))
        ys.append(nmod_poly(cc,p))
    records=[];indices=sorted(set([z*(n-1)//15 for z in range(16)]+[i for i,c in enumerate(r['selected_sources'])if c>=675]))
    for j in indices:
        y=ys[j];found=None
        for m in [0,2,4,8,12,16,20,22]:
            powers=[x**a%G for a in range(m+1)];den=powers+[(v*theta)%G for v in powers];num=den
            cols=[(y*v)%G for v in den]+[-v for v in num]
            M=nmod_mat([[int(v[a])for v in cols]for a in range(d)],p);N,dim=M.nullspace()
            if dim:
                # Nonzero denominator is essential even for discovery.
                for k in range(dim):
                    D=sum((int(N[i,k])*v for i,v in enumerate(den)),nmod_poly([],p))%G
                    P=sum((int(N[len(den)+i,k])*v for i,v in enumerate(num)),nmod_poly([],p))%G
                    if D and D.gcd(G).degree()==0:
                        assert (y*D-P)%G==0;found={'degree_bound':m,'kernel_dimension':dim};break
                if found:break
        records.append({'selected_position':j,'original_source':r['selected_sources'][j],'short_presentation':found})
        print('MODULAR_THETA_PADE_ONLY',records[-1],flush=True)
    result={'status':'MODULAR_DISCOVERY_ONLY_NOT_MEMBERSHIP','prime':p,'records':records,'seconds':time.monotonic()-start}
    (scratch/'short_rational_discovery.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':run()
