"""A true eight-Pfaffian on the finite ordinary B2s common x axis kills the projected Pfaffian."""
from functools import cache

from scalar_quarter_b2s_ordinary_horizontal_axis import (
    I,J,K,M,R,U,a,b,covered,directions,e,evaluate,normalized_words,p,parent,r,
)


def main():
    values,curve = parent()
    words = normalized_words()
    c,l = (evaluate(v,values) for v in directions())
    x = {"x":K.one,"z":c,"w":l}

    @cache
    def value(f):
        return evaluate(f,values)

    @cache
    def word(w):
        expr = words[w]
        return value(expr),value(expr.diff(p[9]))

    @cache
    def expand_letters(w):
        terms={"":K.one}
        for letter in w:
            choices = x if letter=="E" else {letter:K.one}
            terms = {u+a:f*g for u,f in terms.items() for a,g in choices.items()}
        return terms

    @cache
    def pair(v,w):
        answer=[K.zero,K.zero]
        for v1,f in expand_letters(v).items():
            for w1,g in expand_letters(w).items():
                for j,co in enumerate(word(v1+w1)):
                    answer[j] += f*g*co
        return answer

    @cache
    def gram(v,w):
        combine={"YSZ":("yz","zy"),"YSW":("yw","wy"),"ZSW":("zw","wz")}
        terms=[pair(vv,ww) for vv in combine.get(v,(v,)) for ww in combine.get(w,(w,))]
        return [sum(row[j] for row in terms) for j in (0,1)]

    @cache
    def pf(keys):
        if not keys:
            return [K.one]
        answer=[K.zero]*(len(keys)//2+1)
        for j in range(1,len(keys)):
            ab = gram(keys[0],keys[j])
            if not any(ab):
                continue
            rest = pf(keys[1:j]+keys[j+1:])
            for m,x in enumerate(ab):
                for n,y in enumerate(rest):
                    if x and y:
                        answer[m+n] += (-1)**(j+1)*x*y
        while len(answer)>1 and not answer[-1]:
            answer.pop()
        return answer

    basis=("EE","Ez","Ew","zw","wz","yz")
    assert pf(basis)==[R]
    extension=pf(basis+("zy","yw"))
    assert len(extension)==2 and extension[1]==R**3
    phi=-extension[0]/extension[1]
    assert covered(phi)
    projected=pf(("EE","Ez","Ew","ZSW","YSZ","YSW"))
    principal=sum(f*phi**j for j,f in enumerate(projected))
    assert principal and covered(principal)
    assert not principal.numer.rem(curve)
    print("PASS all finite ordinary common x axes, two marked word equations, unit Cramer pivots, forced phase and exact projected Pfaffian obstruction")


if __name__=="__main__":
    main()
