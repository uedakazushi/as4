#!/usr/bin/env python3
"""Parse existing native chart outputs,ignoring only harmless // comments.

No native rerun. All full rational unit products are recomputed.
"""
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT
from first_I_simple_tau3_closed_source import generate


def run():
    begin=time.monotonic();ctx,Q,Pf,P,meta=generate();source=Q+Pf[:15];order=[8,0,1,2,3,4,5,6,7];work=ROOT/'work/first_I_simple_tau3_projective';assert not(work/'parsed_report.json').exists();records=[]
    for chart,pivot in enumerate(order):
        folder=work/('chart'+str(chart));lines=(folder/'native.out').read_text().splitlines();assert not any(q.lstrip().startswith('?')for q in lines)
        free=order[chart+1:];names=tuple('u'+str(j)for j in range(len(free)))+('invP',);small=fmpq_mpoly_ctx.get(names);zero=small.constant(0);one=small.constant(1);images=[zero]*9;images[pivot]=one
        for j,z in zip(free,small.gens()[:-1]):images[j]=z
        I=[q.compose(*images)for q in source];I=[q for q in I if q]+[small.gens()[-1]*P.compose(*images)-one];assert[fmpq_mpoly(q.split('=',1)[1],small)for q in lines if q.startswith('INPUT=')]==I
        item={'chart':chart,'pivot':pivot,'earlier_zero':order[:chart],'free_original_coordinates':free,'names':names,'inputs':list(map(str,I))}
        if chart==0:
            assert'GB_END'in lines;item.update(status='SMALL_AFFINE_BASIS_DISCOVERY_NOT_USED_AS_A_COMPLETE_BASIS',basis=[q for q in lines[lines.index('GB_START')+1:lines.index('GB_END')]if q.strip()and not q.lstrip().startswith('//')])
        else:
            assert'WEIGHTS_END'in lines;weights=[fmpq_mpoly(q,small)for q in lines[lines.index('WEIGHTS_START')+1:lines.index('WEIGHTS_END')]if q.strip()and not q.lstrip().startswith('//')];assert len(weights)==len(I)and sum(len(w)for w in weights)<=100000
            assert sum((w*q for w,q in zip(weights,I)),zero)==one;bad=weights[:];bad[-1]+=one;assert sum((w*q for w,q in zip(bad,I)),zero)!=one;item.update(status='FULL_ORIGINAL_BOUNDARY_CHART_POSITIVE_UNIT',weights=list(map(str,weights)),actual_changed_weight_rejected=True)
        records.append(item);print('TAU3_REPARSED_CHART',chart,item['status'],flush=True)
    report={'status':'ALL_EIGHT_V11_ZERO_BOUNDARY_CHARTS_POSITIVE_UNIT_DISCOVERY','charts':records,'seconds':time.monotonic()-begin};(work/'parsed_report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
