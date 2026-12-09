#!/usr/bin/env python3
"""Bounded S21-unit Gaussian certificate for original Q2/Q3 global ranks.

Only actual units of the declared localization may be inverted. A completed
pivot path gives a unit minor valid at every closed S21 parameter; generic
rank upper bounds come from the existing characteristic-zero theorem.
"""
import argparse
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import time

from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly,fmpq_poly
from exact_parameter_fraction import RF,PC,ZERO,ONE
from diagnose_first_I_A0_root import ROOT,prepare
from first_I_unit_lift_probe import generate


class Units:
    def __init__(self,texts):
        atoms=[]
        for s in texts:
            f=fmpz_mpoly(s,PC);content,factors=f.factor()
            for a,e in factors:
                if a not in atoms:atoms.append(a)
        self.atoms=atoms;self.cache={}
    def strip(self,p):
        q=p;part=PC.constant(1)
        assert q
        for a in self.atoms:
            while q.degrees()!=(0,0):
                g=q.gcd(a)
                if g.degrees()==(0,0):break
                q//=g;part*=g
        return part,q
    def test(self,p):
        key=str(p)
        if key in self.cache:return self.cache[key]
        q=p;ex=[]
        if not q:self.cache[key]=None;return None
        for a in self.atoms:
            count=0
            while q.degrees()!=(0,0):
                g=q.gcd(a)
                if g.degrees()==(0,0):break
                q//=g;count+=1
            ex.append(count)
        result={'constant':str(q),'atom_exponents':ex} if q.degrees()==(0,0) else None
        self.cache[key]=result;return result


def bezout_row(rows,active,units):
    """Append a legitimate row combination, not a forbidden nonunit inverse."""
    by_column={}
    for i in active:
        for j,c in rows[i].items():
            unit,residual=units.strip(c.num)
            degree=residual.degrees()
            for axis in (0,1):
                if degree[1-axis]==0:
                    d={e[axis]:int(a) for e,a in residual.to_dict().items()}
                    f=fmpq_poly([d.get(h,0) for h in range(max(d)+1)])
                    by_column.setdefault((j,axis),[]).append((len(residual),i,unit,c.den,f))
    def embed(q,axis):
        den=math.lcm(*(int(c.denominator) for c in q.coeffs())) if q else 1
        dd={((h,0) if axis==0 else (0,h)):int(c*den) for h,c in enumerate(q.coeffs()) if c}
        return RF(PC.from_dict(dd),PC.constant(den))
    for (j,axis),entries in sorted(by_column.items(),key=lambda x:sum(t[0] for t in x[1])):
        entries.sort(key=lambda x:x[0])
        for a,b in itertools.combinations(entries[:24],2):
            _,i,ui,di,fi=a;_,h,uh,dh,fh=b
            g,s,t=fi.xgcd(fh)
            gg=embed(g,axis)
            if units.test(gg.num) is None:continue
            ci=embed(s,axis)*RF(di,ui);ch=embed(t,axis)*RF(dh,uh)
            assert units.test(ci.den) is not None and units.test(ch.den) is not None
            result={}
            for ri,c in [(i,ci),(h,ch)]:
                for col,v in rows[ri].items():
                    value=result.get(col,ZERO)+c*v
                    if value:result[col]=value
                    else:result.pop(col,None)
            assert result[j]==gg
            return result,{'source_rows':[i,h],'coefficients':[ci.encode(),ch.encode()],
                           'Bezout_axis':axis,'pivot_column':j}
    return None


def ideal_row(rows,active,units,scratch,call_counter,deadline):
    """Discover a localized Bezout witness in a two-variable column ideal.

Singular is used only to propose polynomial coefficients. The actual row
identity and every permitted denominator are checked again with RF below.
    """
    columns={}
    for i in active:
        for j,c in rows[i].items():
            part,residual=units.strip(c.num)
            columns.setdefault(j,[]).append((len(residual),i,part,c.den,residual))
    u=PC.constant(1)
    for atom in units.atoms:u*=atom
    targets=[PC.constant(1)]+units.atoms+[a*a for a in units.atoms]+[u,u*u,u**3]
    for col,entries in sorted(columns.items(),key=lambda kv:sum(e[0] for e in kv[1])):
        remaining=deadline-time.monotonic();assert remaining>0,'finite column-ideal time cap'
        assert call_counter[0]<12,'finite twelve column-ideal call gate'
        call_counter[0]+=1
        unique=[];seen=set()
        for item in sorted(entries,key=lambda x:x[0]):
            key=str(item[-1])
            if key not in seen:unique.append(item);seen.add(key)
            if len(unique)==24:break
        folder=scratch/('column_ideal_'+str(call_counter[0]));folder.mkdir(parents=True,exist_ok=True)
        output=folder/'weights.txt'
        output.unlink(missing_ok=True)
        text='ring R=0,(k,tau),dp;ideal I='+','.join('('+str(e[-1])+')' for e in unique)+';\n'
        text+='ideal G=std(I);ideal T='+','.join('('+str(t)+')' for t in targets)+';\n'
        text+='int i;int hit=0;for(i=1;i<=size(T);i++){if(reduce(T[i],G)==0){hit=i;break;}}\n'
        text+='if(hit==0){"NO_SUPPORTED_TARGET";quit;}\n'
        text+='matrix W=lift(I,ideal(T[hit]));matrix A[1][size(I)]=I;matrix B[1][1]=T[hit];matrix err=A*W-B;\n'
        text+='if(err[1,1]!=0){"FAILED_POSITIVE_ROW_IDENTITY";quit;}\n'
        text+='link out=":w '+str(output)+'";write(out,string(hit));write(out,string(nrows(W)));for(i=1;i<=nrows(W);i++){write(out,string(W[i,1]));}close(out);"POSITIVE_COLUMN_IDEAL_WITNESS";quit;\n'
        script=folder/'input.sing';script.write_text(text)
        binary=os.environ.get('AS4_SINGULAR','Singular')
        try:process=subprocess.run([binary,'-q',str(script)],capture_output=True,text=True,timeout=min(30,remaining))
        except subprocess.TimeoutExpired:
            print('COLUMN_IDEAL_TIMEOUT',col,'call',call_counter[0],flush=True);continue
        (folder/'output.txt').write_text(process.stdout+process.stderr)
        if process.returncode or not output.exists() or 'POSITIVE_COLUMN_IDEAL_WITNESS' not in process.stdout or '   ?' in process.stdout:
            print('COLUMN_IDEAL_NO_WITNESS',col,'call',call_counter[0],flush=True);continue
        lines=output.read_text().splitlines();hit,count=int(lines[0]),int(lines[1])
        assert count==len(unique) and len(lines)==count+2
        qq=fmpq_mpoly_ctx.get(('k','tau'))
        def scalar(text):
            f=fmpq_mpoly(text,qq);d=math.lcm(*(int(c.denominator) for c in f.coeffs())) if f else 1
            return RF(PC.from_dict({e:int(c*d) for e,c in f.to_dict().items()}),PC.constant(d))
        coefficients=[];source_rows=[];result={}
        for item,line in zip(unique,lines[2:]):
            _,ri,part,den,residual=item;c=scalar(line)*RF(den,part)
            if not c:continue
            assert units.test(c.den) is not None
            source_rows.append(ri);coefficients.append(c.encode())
            for j,v in rows[ri].items():
                value=result.get(j,ZERO)+c*v
                if value:result[j]=value
                else:result.pop(j,None)
        assert result[col]==RF(targets[hit-1]) and units.test(result[col].num) is not None
        return result,{'source_rows':source_rows,'coefficients':coefficients,'pivot_column':col,
                       'localized_column_ideal_target':str(targets[hit-1])}
    return None


def source(scratch):
    prepare(scratch)
    model=json.loads((scratch/'work/5889_double_surface_conditional_model.json').read_text())
    wc=fmpq_mpoly_ctx.get(tuple('w'+str(i) for i in range(9))+('k','tau'))
    output=[]
    for s in model['quadrics']:
        f=fmpq_mpoly(s,wc);den=math.lcm(*(int(c.denominator) for c in f.coeffs()));groups={}
        for e,c in f.to_dict().items():groups.setdefault(e[:9],{})[e[9:]]=int(c*den)
        output.append({m:RF(PC.from_dict(v)) for m,v in groups.items()})
    return output


def matrix(quadrics,degree):
    mons=[tuple(ix.count(j) for j in range(9)) for ix in itertools.combinations_with_replacement(range(9),degree)]
    where={m:i for i,m in enumerate(mons)}
    columns=quadrics if degree==2 else [
        {tuple(a+int(j==h) for j,a in enumerate(m)):c for m,c in q.items()}
        for q in quadrics for h in range(9)]
    rows=[{} for _ in mons]
    for j,q in enumerate(columns):
        for m,c in q.items():rows[where[m]][j]=c
    return rows,len(columns)


def eliminate(rows,ncols,goal,units,budget=300,expected=None,scratch=None,call_counter=None):
    start=time.monotonic();active=set(range(len(rows)))
    support=[set() for _ in range(ncols)]
    for i,row in enumerate(rows):
        for j in row:support[j].add(i)
    history=[]
    while len(history)<goal:
        assert time.monotonic()-start<budget,('finite unit-elimination time cap',len(history))
        if expected is None:
            choices=sorted(((len(rows[i])-1)*(len(support[j])-1),i,j)
                           for i in active for j in rows[i])
            selected=None
            for fill,i,j in choices:
                unit=units.test(rows[i][j].num)
                if unit is not None:selected=(fill,i,j,unit);break
            combination=None
            if selected is None:
                added=bezout_row(rows,active,units)
                if added is None and scratch is not None:
                    added=ideal_row(rows,active,units,scratch,call_counter,start+budget)
                assert added is not None,('no unit or supported Bezout row; no global rank conclusion',len(history))
                newrow,combination=added;i=len(rows);rows.append(newrow);active.add(i)
                for j in newrow:support[j].add(i)
                j=combination['pivot_column']
                selected=((len(newrow)-1)*(len(support[j])-1),i,j,units.test(newrow[j].num))
                print('BEZOUT_ROW',len(history),combination['source_rows'],'newrow',i,flush=True)
            fill,i,j,unit=selected
        else:
            record=expected[len(history)];combination=record.get('row_combination')
            if combination is not None:
                newrow={}
                for ri,co in zip(combination['source_rows'],combination['coefficients']):
                    c=RF.decode(co);assert units.test(c.den) is not None
                    for col,v in rows[ri].items():
                        value=newrow.get(col,ZERO)+c*v
                        if value:newrow[col]=value
                        else:newrow.pop(col,None)
                ii=len(rows);rows.append(newrow);active.add(ii)
                for jj in newrow:support[jj].add(ii)
            i,j=record['row'],record['column']
            assert i in active and j in rows[i]
            assert rows[i][j].encode()==record['pivot'],'fresh actual pivot differs'
            unit=units.test(rows[i][j].num);assert unit is not None
            fill=(len(rows[i])-1)*(len(support[j])-1)
        pivot=rows[i][j]
        den_unit=units.test(pivot.den);assert den_unit is not None
        assert fill<=20000,('finite fill gate',fill)
        record={'row':i,'column':j,'pivot':pivot.encode(),'numerator_unit':unit,'denominator_unit':den_unit}
        if combination is not None:record['row_combination']=combination
        if expected is not None:assert record==expected[len(history)]
        inv=ONE/pivot
        normalized={k:c*inv for k,c in rows[i].items() if k!=j}
        for h in list(support[j]):
            if h==i:continue
            row=rows[h];factor=row.pop(j)
            for k,c in normalized.items():
                old=row.get(k,ZERO);new=old-factor*c
                assert new.complexity()<=16384,'finite coefficient-complexity gate'
                if new:
                    row[k]=new
                    if not old:support[k].add(h)
                elif k in row:
                    del row[k];support[k].discard(h)
        for k in rows[i]:support[k].discard(i)
        support[j].clear();rows[i]={};active.remove(i);history.append(record)
        if len(history)%10==0:print('S21_UNIT_PIVOTS',len(history),'of',goal,'cells',sum(map(len,rows)),
                                  'seconds',time.monotonic()-start,flush=True)
    assert len({r['row'] for r in history})==goal and len({r['column'] for r in history})==goal
    print('PASS_UNIT_ROW_RANK',goal,'seconds',time.monotonic()-start,flush=True)
    return history


def discover(scratch):
    q=source(scratch);texts=generate(scratch/'S21_input')['S21_factors'];units=Units(texts)
    results=[]
    call_counter=[0]
    for degree,rank in [(2,15),(3,117)]:
        rows,ncols=matrix(q,degree)
        original_rows=len(rows)
        history=eliminate(rows,ncols,rank,units,scratch=scratch,call_counter=call_counter)
        results.append({'degree':degree,'shape':[original_rows,ncols],'extended_rows':len(rows),'rank_lower':rank,'unit_pivots':history})
    result={'status':'GLOBAL_S21_UNIT_ROW_COMBINATION_RANK_Q2_Q3','coefficient_ring':'S21^-1 QQ[k,tau]',
            'S21_factors':texts,'irreducible_unit_atoms':list(map(str,units.atoms)),'results':results,
            'rank_upper_dependency':'Existing characteristic-zero generic Q2/Q3 ranks15/117; all larger polynomial minors identically zero.'}
    (scratch/'uniform_cubic_rank.json').write_text(json.dumps(result,indent=2)+'\n')
    print('PASS_GLOBAL_S21_Q2_Q3_UNIT_MINORS',flush=True)
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_uniform_cubic_rank')
    args=ap.parse_args();discover(args.scratch.resolve())
