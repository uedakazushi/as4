#!/usr/bin/env python3
"""Bounded exact determinant search for a global S21 Q2 minor.

Intermediate Bareiss pivots need not be units; only the final determinant
is tested. Modular row selection is discovery, exact determinant replay
supplies the mathematical certificate.
"""
import argparse
import json
from pathlib import Path
import time

from flint import nmod_mat
from first_I_uniform_cubic_rank import ROOT,PC,Units,source,matrix,generate
from first_I_cyclotomic_closed_point_lift import pivots


def determinant(matrix):
    a=[row[:] for row in matrix];n=len(a);previous=PC.constant(1);sign=1
    for i in range(n-1):
        if not a[i][i]:
            h=next(j for j in range(i+1,n) if a[j][i]);a[i],a[h]=a[h],a[i];sign=-sign
        p=a[i][i]
        for h in range(i+1,n):
            for j in range(i+1,n):
                v=p*a[h][j]-a[h][i]*a[i][j]
                q=v//previous;assert q*previous==v
                assert len(q)<=65536,'finite determinant term gate'
                a[h][j]=q
            a[h][i]=PC.constant(0)
        previous=p
    return sign*a[-1][-1]


def run(scratch):
    start=time.monotonic();qs=source(scratch);rows,nc=matrix(qs,2);assert nc==15
    units=Units(generate(scratch/'S21_input')['S21_factors'])
    dense=[[row.get(j,None).num if j in row else PC.constant(0) for j in range(nc)] for row in rows]
    results=[];seen=set()
    for k,tau in [(4,3),(6,3),(7,3),(4,1),(6,1),(7,1),(4,5),(6,5),(7,5),(11,3),(13,3),(17,3)]:
        assert time.monotonic()-start<120,'finite determinant search budget'
        m=nmod_mat([[int(c(k,tau))%1009 for c in row] for row in dense],1009)
        ids=pivots(m.transpose())
        if len(ids)!=15 or tuple(ids) in seen:continue
        seen.add(tuple(ids));d=determinant([[dense[i][j] for j in range(15)] for i in ids]);assert d
        unit=units.test(d)
        r={'rows':ids,'point':[k,tau],'determinant':str(d),'unit':unit};results.append(r)
        print('EXACT_Q2_MINOR',len(results),'degrees',d.degrees(),'terms',len(d),'unit',unit is not None,
              'seconds',time.monotonic()-start,flush=True)
        if unit is not None:break
    result={'status':'EXACT_Q2_UNIT_MINOR' if any(r['unit'] is not None for r in results) else 'NO_GLOBAL_UNIT_MINOR_YET',
            'candidates':results,'seconds':time.monotonic()-start}
    (scratch/'minor_report.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_quadratic_minor_probe')
    args=ap.parse_args();run(args.scratch.resolve())
