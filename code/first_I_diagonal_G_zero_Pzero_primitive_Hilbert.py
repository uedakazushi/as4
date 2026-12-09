"""Different representation after the full128-row RF degree102 gate stop.

Use6 actual full-flattening rows, exact primitive row scalings,then48 cubic
sources. Coordinate100/40000bits/1m products,120s/2GiB unchanged.
Only generic rank is computed; any closed consequence needs polynomial
upper-rank extension on the ORIGINAL regular full-flattening cubic source.
"""
import json,resource,signal,time
from first_I_diagonal_h1_G_zero_balanced_tensors import construct
from first_I_diagonal_LM_zero_Pzero_tensor import rref
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,F,E,r,one,n,eta,rho,v,C,W,R,P,source=construct('Pzero');assert all(not c.a.b and not c.b for row in W for c in row);W=[[c.a.a for c in row]for row in W];wr,wp,wi,wv=rref(W,B);assert len(wr)==6;rows=[];scales=[];relations=[]
    for ix in wi:
        row,scale=primitive(dict(enumerate(W[ix])),B);rel=[row[j]for j in range(16)];assert all(c==scale*a for c,a in zip(W[ix],rel));relations.append(rel);scales.append(scale)
        for j in range(4):
            a=[B.zero]*64;b=a[:]
            for k,c in enumerate(rel):a[16*j+k]=c;b[4*k+j]=c
            rows.extend([a,b])
    print('G_ZERO_PRIMITIVE6_CUBIC_START','degree',B.max_degrees,'products',B.multiplications,flush=True);nf,pc,rr,pv=rref(rows,B);rnk=len(nf);out={'status':'EXACT_GENERIC_G_ZERO_PZERO_PRIMITIVE_CUBIC_SOURCE_RANK','original_balanced_tensor':source,'actual_W_relation_rows':wi,'row_scales':[encode(c)for c in scales],'primitive_relations':[[encode(c)for c in row]for row in relations],'rank':rnk,'quadratic_A3_dimension_generic':64-rnk,'cubic_RREF':[[encode(c)for c in row]for row in nf],'cubic_pivot_columns':pc,'cubic_pivot_rows':rr,'cubic_pivot_values':[encode(c)for c in pv],'base_max_degree':B.max_degrees,'base_products':B.multiplications};(ROOT/'work/first_I_diagonal_G_zero_Pzero_primitive_Hilbert.json').write_text(json.dumps(out,indent=2)+'\n');signal.alarm(0);print('G_ZERO_PRIMITIVE6_EXACT','rank',rnk,'A3',64-rnk,'degree',B.max_degrees,'products',B.multiplications,'seconds',time.monotonic()-start,flush=True);return out


if __name__=='__main__':run()
