"""Reproducible exact certificates for the Zhang--Zhang Q and V families.

Run: python code/verify_qv.py  (dependency: SymPy 1.14.0)
Output: certificates/qv_certificate.json, relative to this project directory.

The generator order is x1,x2,x3,x4.  The right cycle is abcd -> dabc.
The column-image matrix nu satisfies (nu tensor id^3) tau(w) = -w.
The local variable `mu` below denotes this nu, not its inverse convention.

Symbolic identities and explicit nonvanishing minors certify all nonzero
parameters; h=1 is used only to construct a normalized candidate tensor and
check its one-dimensional top space at that reference point.  The universal
PBW identities imply the top-space dimension for every nonzero parameter.
This script is a finite certificate for these two families, not an algorithm
for classifying all four-dimensional AS-regular algebras.
"""
from itertools import product
import json
from pathlib import Path
import sympy as s
from functools import lru_cache

h=s.symbols('h',nonzero=True)
words=list(product(range(4),repeat=4))
wi={w:i for i,w in enumerate(words)}
ordered=[(i,j) for i in range(4) for j in range(i,4)]

def rules(family,par=1):
    z={
       (1,0):{(0,1):-1 if family=='Q' else 1},
       (3,2):{(2,3):-1},
    }
    if family=='Q':
        z.update({
          (2,0):{(0,3):par},
          (2,1):{(0,2):par,(1,2):par,(0,3):par},
          (3,0):{(0,2):-par},
          (3,1):{(0,2):par,(0,3):-par,(1,3):par},
        })
    else:
        z.update({
          (2,0):{(1,2):par,(0,3):par},
          (2,1):{(1,2):par},
          (3,0):{(0,2):-par,(1,2):par},
          (3,1):{(1,3):par},
        })
    return z

def constraint_matrix(family,par=1):
    rr=rules(family,par)
    rows=[]
    for slot in range(3):
      for outside in product(range(4),repeat=2):
        def full(pair):
            return outside[:slot]+pair+outside[slot:]
        for normal in ordered:
          row={wi[full(normal)]:s.Integer(1)}
          for bad,terms in rr.items():
            if normal in terms:
              row[wi[full(bad)]]=terms[normal]
          rows.append(row)
    return s.MutableSparseMatrix(len(rows),256,{(i,j):v for i,r in enumerate(rows) for j,v in r.items()})

def cyclic_twist(vec):
    # c(v1 v2 v3 v4) = v4 v1 v2 v3.
    head=s.Matrix(4,64,lambda i,j:vec[i*64+j])
    cyc=s.Matrix(4,64,lambda i,j:vec[wi[tuple(words[j][1:])+(i,)]])
    # simpler explicit index: words[j]=(0,j0,j1,j2)
    ids=list(head.rref()[1])
    assert len(ids)==4
    T=cyc[:,ids]*head[:,ids].inv()
    assert all(s.simplify(v)==0 for v in (T*head-cyc))
    mu=-s.simplify(T.inv())
    assert all(s.simplify(v)==0 for v in (mu*cyc+head))
    return mu

def normal_form(family,poly):
    rr=rules(family,h)
    @lru_cache(None)
    def one(word):
        for slot in range(len(word)-1):
            pair=word[slot:slot+2]
            if pair in rr:
                out={}
                for rep,coeff in rr[pair].items():
                    ww=word[:slot]+rep+word[slot+2:]
                    for t,c in one(ww).items():out[t]=out.get(t,0)+coeff*c
                return {t:s.expand(c) for t,c in out.items() if s.expand(c)!=0}
        return {word:s.Integer(1)}
    out={}
    for word,coeff in poly.items():
        for t,c in one(word).items():out[t]=out.get(t,0)+coeff*c
    return {t:s.expand(c) for t,c in out.items() if s.expand(c)!=0}

def overlaps(family):
    rr=rules(family,h)
    data={}
    for a,b,c in product(range(4),repeat=3):
      if a>b>c:
        p={}
        for w,v in rr[(a,b)].items():p[w+(c,)]=p.get(w+(c,),0)+v
        for w,v in rr[(b,c)].items():p[(a,)+w]=p.get((a,)+w,0)-v
        nf=normal_form(family,p)
        assert not nf
        data[''.join(str(x+1) for x in (a,b,c))]='0'
    return data

def anticommutator(family,u,v):
    pp={}
    for a,c in u.items():
      for b,d in v.items():
        pp[(a,b)]=pp.get((a,b),0)+c*d
        pp[(b,a)]=pp.get((b,a),0)+c*d
    return normal_form(family,pp)

def main():
  report={"metadata": {
      "status": "PASS",
      "coefficient_ring": "Q[h,h^-1]; Q(i)[h,h^-1] for anticommutators",
      "nakayama_convention": "(nu tensor id^3) tau(w) = -w; column images",
      "relation_order": ["21", "43", "31", "32", "41", "42"],
      "kernel_dimension_reference_parameter": "h=1",
      "scope": "Exact identities for Q,V, not a universal regularity test"
  }}
  for fam in ['Q','V']:
    C=constraint_matrix(fam)
    ns=C.nullspace()
    assert len(ns)==1
    vec=ns[0]
    # h-twist by sigma=diag(h,h,1,1) gives id x sigma^-1 x ... x sigma^-3.
    vh=s.Matrix([s.expand(c*h**(5-sum(j for j,v in enumerate(w) if v<2))) for w,c in zip(words,vec)])
    assert all(s.simplify(v)==0 for v in constraint_matrix(fam,h)*vh)
    mu=cyclic_twist(vh)
    expected = s.Matrix([
      [h**2 if fam == 'Q' else -h**2,0,0,0],
      [0 if fam == 'Q' else h**2,-h**2 if fam == 'Q' else h**2,0,0],
      [0,0,0,-h**-2],
      [0,0,h**-2,0]
    ])
    assert all(s.simplify(x) == 0 for x in mu - expected)
    terms={''.join(str(x+1) for x in w):str(c) for w,c in zip(words,vh) if c}
    flatten_ranks=[s.Matrix(4**i,4**(4-i),list(vec)).rank() for i in [1,2,3]]
    assert flatten_ranks==[4,6,4]
    bad=list(rules(fam,h))
    Crr=s.Matrix(6,6,lambda i,j:vh[wi[bad[i]+bad[j]]])
    assert s.factor(Crr.det())==h**8
    relation_vectors=[]
    for lead,tail in rules(fam,h).items():
        d={lead:s.Integer(1)}
        for term,coef in tail.items():d[term]=-coef
        relation_vectors.append(d)
    recon=s.zeros(256,1)
    for i in range(6):
      for j in range(6):
        for aa,cc in relation_vectors[i].items():
          for bb,dd in relation_vectors[j].items():
            recon[wi[aa+bb]]+=Crr[i,j]*cc*dd
    assert all(s.expand(v)==0 for v in recon-vh)
    minor_data={}
    for split in [1,3]:
        flatten=s.Matrix(4**split,4**(4-split),list(vh))
        if split==1:
            rowinds=list(range(4));colinds=list(flatten.subs(h,1).rref()[1])
        else:
            rowinds=list(flatten.subs(h,1).T.rref()[1]);colinds=list(range(4))
        rwords=list(product(range(1,5),repeat=split))
        cwords=list(product(range(1,5),repeat=4-split))
        mm=flatten[rowinds,colinds]
        expected_sign = 1 if (fam == 'Q' and split == 1) or (fam == 'V' and split == 3) else -1
        assert s.factor(mm.det()) == expected_sign * h**12
        minor_data[str(split)]={'rows':[''.join(map(str,rwords[i])) for i in rowinds],'columns':[''.join(map(str,cwords[i])) for i in colinds],'matrix':[[str(x) for x in mm.row(j)] for j in range(4)],'determinant':str(s.factor(mm.det()))}
    report[fam]={'kernel_dimension_at_h1':len(ns),'terms':terms,'nu_rows_column_images':[[str(mu[i,j]) for j in range(4)] for i in range(4)],'charpoly':str(s.factor(mu.charpoly().as_expr())),'overlaps':overlaps(fam),'flattening_ranks_h1':flatten_ranks,'C_RtensorR':[[str(x) for x in Crr.row(j)] for j in range(6)],'C_determinant':str(s.factor(Crr.det())),'outer_minors':minor_data}
    print(fam,mu,report[fam]['charpoly'],len(terms),flush=True)
  for ep in [1,-1]:
    u0={1:1}; u1={2:1,3:ep*s.I}
    v0={0:2,1:-1}; v1={2:1,3:-ep*s.I}
    pairs=[(u0,v0),(u0,v1),(u1,v0),(u1,v1)]
    ant=[anticommutator('V',u,v) for u,v in pairs]
    rows=[(0,1),(1,3),(0,2),(2,2)]
    mm=s.Matrix([[p.get(row,0) for p in ant] for row in rows])
    dd=s.factor(mm.det())
    assert s.simplify(dd+16*ep*s.I*(1+h)*(1-ep*s.I*h))==0
    report['resonance_epsilon_'+str(ep)]={'matrix_rows':['12','24','13','33'],'matrix':[[str(x) for x in mm.row(j)] for j in range(4)],'determinant':str(dd)}
    print('resonance epsilon',ep,'determinant',dd,flush=True)
  output=Path(__file__).resolve().parents[1] / 'certificates' / 'qv_certificate.json'
  output.parent.mkdir(parents=True, exist_ok=True)
  output.write_text(json.dumps(report,indent=2) + '\n')
  print('PASS: Q/V symbolic certificates; output:', output, flush=True)

if __name__=='__main__': main()
