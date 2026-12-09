"""Portable exact polynomial certificate check using a proved degree bound.

D+1 exact integer evaluations certify an identity of degree <=D. This is
polynomial interpolation, not a finite-field or numerical sampling argument.
"""
import gzip,json,math
from pathlib import Path
import sympy as s


def verify_module(source,target,p,selection,certificate):
    data=json.loads(gzip.decompress(Path(certificate).read_bytes()))
    lengths=data['lengths'];flat=data['coefficients'];polys=[];cursor=0
    for n in lengths:
        polys.append([(flat[cursor+2*j],flat[cursor+2*j+1]) for j in range(n)])
        cursor+=2*n
    assert cursor==len(flat) and len(polys)==619
    mons=[tuple(m) for m in selection['monomials']];chosen=selection['columns']
    assert len(mons)==20 and set(mons)=={(i,j,k) for i in range(4) for j in range(4-i) for k in range(4-i-j)}
    assert len(chosen)==103 and len(set(chosen))==103 and all(0<=j<120 for j in chosen)
    x,y,v=s.symbols('x y v');raw=[];den=1
    def coeff(e):
        nonlocal den
        pp=s.Poly(e,p,domain=s.QQ_I);out=[]
        for value in reversed(pp.all_coeffs()):
            re,im=value.as_real_imag();den=s.ilcm(den,s.denom(re),s.denom(im));out.append((re,im))
        out=tuple(out)
        if out not in raw:raw.append(out)
        return raw.index(out)
    def terms(row):
        return [{mon:coeff(co) for mon,co in s.Poly(e,x,y,v,domain=s.QQ_I.poly_ring(p)).terms()} for e in row]
    mt=[terms(row) for row in source.tolist()];lt=[terms(row) for row in target.tolist()]
    columns=[]
    for row in mt:
        for mon in mons:
            columns.append({(comp,tuple(a+b for a,b in zip(mm,mon))):co for comp,f in enumerate(row) for mm,co in f.items()})
    targets=[{(comp,mm):co for comp,f in enumerate(row) for mm,co in f.items()} for row in lt]
    keys=sorted(set().union(*(set(col) for col in columns+targets)))
    rows=[[(j,columns[col][key]) for j,col in enumerate(chosen) if key in columns[col]] for key in keys]
    tar=[[t.get(key) for t in targets] for key in keys]
    coefficients=[[(int(den*re),int(den*im)) for re,im in row] for row in raw]
    degree_bound=max(len(row)-1 for row in coefficients)+max(lengths)-1
    assert len(keys)==135
    def evaluate(row,value):
        re=im=0
        for a,b in reversed(row):re=re*value+a;im=im*value+b
        return re,im
    def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
    first=-(degree_bound//2)
    for value in range(first,first+degree_bound+1):
        cc=[evaluate(row,value) for row in coefficients]
        xx=[evaluate(row,value) for row in polys];dd=xx[0]
        for row,expected in zip(rows,tar):
            for k,co in enumerate(expected):
                re,im=mul(cc[co],dd) if co is not None else (0,0)
                for j,ai in row:
                    ar,bi=mul(cc[ai],xx[1+6*j+k]);re-=ar;im-=bi
                assert re==0 and im==0,(value,k)
    den_poly=s.Poly(sum((re+s.I*im)*p**j for j,(re,im) in enumerate(polys[0])),p,domain=s.QQ_I)
    assert not den_poly.is_zero
    return den_poly,{'rows':len(keys),'degree_bound':degree_bound,'exact_integer_evaluations':degree_bound+1,
                     'complex_selected_columns':len(chosen),'coefficient_degree_in_x_y_v':3}


if __name__=='__main__':
    d=json.loads(Path('certificates/quantum_general33_system.json').read_text());p=s.symbols('p')
    M=s.Matrix([[s.sympify(e) for e in row] for row in d['cleared_module_rows']])
    L=s.Matrix([[s.sympify(e) for e in row] for row in d['cleared_target_rows']])
    den,report=verify_module(M,L,p,d['selection'],'certificates/quantum_general33_module.json.gz')
    print('PASS:',report)
