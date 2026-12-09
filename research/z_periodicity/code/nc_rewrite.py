"""Exact terminating quadratic path reductions over a periodic vertex set."""
from functools import lru_cache
from itertools import product
import sympy as s

def require(test, message):
    if not test:
        raise RuntimeError(message)

def clean(p):
    return {w:s.expand(c) for w,c in p.items() if s.expand(c) != 0}

def addto(p, w, c):
    p[w] = p.get(w, s.S.Zero) + c

class Reduction:
    def __init__(self, rules):
        self.rules=rules
        self.period=len(rules)
    def rewrite(self, word, start, pos):
        out={}
        for mid,c in self.rules[(start+pos)%self.period][word[pos:pos+2]].items():
            addto(out, word[:pos]+mid+word[pos+2:], c)
        return clean(out)
    @lru_cache(None)
    def nf(self, word, start):
        for pos in range(len(word)-1):
            if word[pos:pos+2] in self.rules[(start+pos)%self.period]:
                return self.reduce(self.rewrite(word,start,pos),start)
        return {word:s.S.One}
    def reduce(self,p,start):
        out={}
        for w,c in p.items():
            for v,d in self.nf(w,start%self.period).items(): addto(out,v,c*d)
        return clean(out)
    def ambiguities(self):
        count=0
        for start in range(self.period):
            for w in product(range(4),repeat=3):
                if w[:2] in self.rules[start] and w[1:] in self.rules[(start+1)%self.period]:
                    a=self.reduce(self.rewrite(w,start,0),start)
                    b=self.reduce(self.rewrite(w,start,1),start)
                    require(a==b, f'Nonconfluent: {start=} {w=} {a=} {b=}')
                    count+=1
        return count
    def check_order(self):
        for rules in self.rules:
            for left,right in rules.items():
                for w in right:
                    require(len(w)==2 and w < left, f'Order failure {left=} {w=}')

