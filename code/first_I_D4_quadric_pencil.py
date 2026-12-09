#!/usr/bin/env python3
"""A fresh positive quadric-pencil frame on the rational D4 parameter curve."""
import itertools,json,math,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_pencil_boundary_field import SOURCE

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_D4_quadric_pencil';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'discovery.json').exists(),'do not repeat completed D4 pencil stage'
    def expired(a,b):raise TimeoutError('600-second D4 positive pencil stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);geom=archive(SOURCE);names=('m0','m1')+tuple('s'+str(i)for i in range(6));wc=fmpq_mpoly_ctx.get(names+('k','tau'));x=fmpq_poly([0,1]);A=x**4+2*x**3-6*x*x+2*x+1;B=x**3+x;Q=[];scales=[];restr=[];contents=[]
    for text in geom['adapted_quadrics']:
        p=fmpq_mpoly(text,wc);D=int(p.degrees()[-1]);dd={}
        for e,c in p.to_dict().items():m=e[:8];dd[m]=dd.get(m,fmpq_poly([]))+c*x**int(e[-2])*A**int(e[-1])*B**(D-int(e[-1]))
        g=fmpq_poly([])
        for c in dd.values():g=g.gcd(c)
        assert g;dd={m:c/g for m,c in dd.items()};assert all(isinstance(c,fmpq_poly)for c in dd.values());Q.append(dd);scales.append({'tau_B_power':D,'polynomial_content':list(map(str,g.coeffs()))});rr={m:c for m,c in dd.items()if not m[0]and not m[1]};h=fmpq_poly([])
        for c in rr.values():h=h.gcd(c)
        if not h:h=fmpq_poly([1])
        contents.append(h);restr.append({m:c/h for m,c in rr.items()})
    cases=archive('research_inputs/first_I_D4_intersections.json')['records'];points=[Point(*r['witness']['reflected_point'],r['witness']['prime'])for r in cases];lcm=fmpq_poly([1])
    for c in contents:lcm=lcm*c/lcm.gcd(c)
    attempts=[];selected=None
    for K in range(19):
        unknowns=[(j,a)for j in range(15)for a in range(K+1)];assert len(unknowns)<=288;cols=[];rowset=set()
        for j,a in unknowns:
            dd={(m,b+a):c for m,p in restr[j].items()for b,c in enumerate(p.coeffs())if c};cols.append(dd);rowset.update(dd)
        rows=sorted(rowset);assert len(rows)<=5000;M=fmpq_mat([[dd.get(r,0)for dd in cols]for r in rows]);R,rank=M.rref();piv=[next(j for j in range(len(cols))if R[i,j])for i in range(rank)];free=[j for j in range(len(cols))if j not in piv];weights=[];values=[[]for pt in points]
        for j in free:
            co={j:fmpq(1)}
            for i,h in enumerate(piv):
                if R[i,j]:co[h]=-R[i,j]
            den=math.lcm(*(int(c.denominator)for c in co.values()));v=[fmpq_poly([])for i in range(15)]
            for h,c in co.items():i,a=unknowns[h];v[i]+=int(c*den)*x**a
            v=[p*(lcm/c)for p,c in zip(v,contents)];g=fmpq_poly([])
            for p in v:g=g.gcd(p)
            if g:v=[p/g for p in v]
            at=[]
            for pt in points:
                vals=[]
                for p in v:c=p(pt.k);assert int(c.denominator)%pt.p;vals.append(int(c.numerator)%pt.p*pow(int(c.denominator),-1,pt.p)%pt.p)
                at.append(vals)
            if all(nmod_mat(values[i]+[a],pt.p).rank()==len(weights)+1 for i,(pt,a)in enumerate(zip(points,at))):
                weights.append(v)
                for i,a in enumerate(at):values[i].append(a)
            if len(weights)==5:break
        rec={'k_degree':K,'unknowns':len(cols),'rows':len(rows),'rank':int(rank),'independent_relations_both_fields':len(weights)};attempts.append(rec);print('D4_POSITIVE_QUADRIC_RELATIONS',rec,'seconds',time.monotonic()-start,flush=True)
        if len(weights)==5:selected=weights;break
    assert selected,'finite288 unknowns exhausted';qc=fmpq_mpoly_ctx.get(('k','u'));k,u=qc.gens();pencil=[];fullrels=[]
    def embed(p):return qc.from_dict({(a,0):c for a,c in enumerate(p.coeffs())if c})
    for weights in selected:
        rel={}
        for w,q in zip(weights,Q):
            for m,c in q.items():rel[m]=rel.get(m,fmpq_poly([]))+w*c
        assert all(not c for m,c in rel.items()if not m[0]and not m[1]);row=[qc.constant(0)for i in range(8)]
        for m,c in rel.items():
            if not c:continue
            inds=[i for i,a in enumerate(m)for h in range(a)];assert len(inds)==2
            if inds==[0,0]:row[0]+=u*embed(c)
            elif inds==[0,1]:row[0]+=embed(c)
            elif inds==[1,1]:row[1]+=embed(c)
            elif inds[0]==0:row[inds[1]]+=u*embed(c)
            else:assert inds[0]==1;row[inds[1]]+=embed(c)
        content=qc.constant(0)
        for c in row:content=content.gcd(c)
        assert content and int(content.degrees()[1])==0;row=[c//content for c in row];pencil.append(list(map(str,row)));fullrels.append({'weights':[list(map(str,p.coeffs()))for p in weights],'linear_row_content':str(content)})
    pencil.append(['1','-u']+['0']*6);assert time.monotonic()-start<600;signal.alarm(0);report={'status':'EXACT_NEW_D4_POSITIVE_QUADRIC_PENCIL_NOT_AS_EXCLUSION','source_quadric_scalings':scales,'primitive_full_quadrics':[[[list(map(int,m)),list(map(str,c.coeffs()))]for m,c in sorted(q.items())]for q in Q],'positive_quadric_relations':fullrels,'new_matrix_E6x8':pencil,'all_marker_zero_source_coefficients_exactly_zero':True,'attempts':attempts};(scratch/'discovery.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
