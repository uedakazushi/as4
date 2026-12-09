"""Append an exact unit-pivot row over QQ[t,t^-1] using polynomial Bezout.

Every appended row is a polynomial combination of existing rows after unit
coordinate denominators are cleared. No arbitrary polynomial is inverted.
"""
import time
from flint import fmpq,fmpq_poly
from exact_laurent_polynomial import LocalPoly

def append_bezout_unit_row(rows,units,rank,field,is_unit,max_seconds=120):
    assert len(field.parameters)==1 and field.allowed=={0}
    started=time.monotonic()
    def native(co):
        assert co.den_exp==(0,)
        dd=co.num.to_dict();aa=[fmpq(0)]*(max((m[0] for m in dd),default=-1)+1)
        for m,c in dd.items():aa[m[0]]=c
        return fmpq_poly(aa)
    def local(pp):return LocalPoly(field,field.context.from_dict({(j,):c for j,c in enumerate(pp) if c}))
    cleared=[]
    for i,row in enumerate(rows[rank:],rank):
        exponent=max((co.den_exp[0] for co in row.values()),default=0)
        if exponent:
            factor=LocalPoly(field,field.power((exponent,)))
            for j,co in list(row.items()):row[j]=co*factor
            cleared.append([i,exponent])
    choice=None
    for column in sorted({j for row in rows[rank:] for j in row}):
        candidates=sorted((native(row[column]).degree(),i) for i,row in enumerate(rows) if i>=rank and column in row)
        gcd=None;selected=[]
        for _,i in candidates:
            pp=native(rows[i][column]);gcd=pp if gcd is None else gcd.gcd(pp);selected.append(i)
            if sum(bool(c) for c in gcd)==1:
                key=(len(selected),sum(len(rows[k]) for k in selected),column)
                if choice is None or key<choice[0]:choice=(key,list(selected))
                break
        if time.monotonic()-started>max_seconds:raise TimeoutError('Bounded Bezout pivot search')
    if choice is None:return None
    (_,_,column),selected=choice
    out=dict(rows[selected[0]]);gcd=native(out[column]);steps=[]
    for i in selected[1:]:
        other=rows[i];aa=native(other[column]);previous=gcd;gcd,ss,tt=gcd.xgcd(aa)
        assert ss*previous+tt*aa==gcd
        S=local(ss);T=local(tt)
        out={j:S*out.get(j,field.zero)+T*other.get(j,field.zero) for j in set(out)|set(other)}
        out={j:co for j,co in out.items() if co}
        assert native(out[column])==gcd
        steps.append({'previous_pivot':str(previous),'other_pivot':str(aa),'s':str(ss),'t':str(tt),'gcd':str(gcd)})
    assert is_unit(out[column])
    rows.append(out);units.append({j for j,co in out.items() if is_unit(co)})
    return {'column':column,'source_rows':selected,'unit_denominator_clearings':cleared,'steps':steps,'unit_pivot':str(gcd)}
