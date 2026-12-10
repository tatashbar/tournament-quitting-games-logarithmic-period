#!/usr/bin/env python3
"""Second exact computation of the regrets of the four-player tournament triangle construction.

Self-contained: it imports nothing from the other programs.  It solves the balance
equations by elimination and evaluates every phase with its own code.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod

N_PLAYERS=4
RHO=F(1,50)
ELL=F(61,10)
MASKS=range(16)
PAIRS=list(combinations(range(4),2))


def all_cases():
    for bits in product((0,1), repeat=6):
        arcs={pair if bit else pair[::-1] for pair,bit in zip(PAIRS,bits)}
        degrees=[sum(i==x for x,y in arcs) for i in range(4)]
        if not all(0<d<3 for d in degrees):
            continue
        triangles=set()
        for a,b,c in permutations(range(4),3):
            t=frozenset((a,b,c))
            if a!=min(t) or not {(a,b),(b,c),(c,a)} <= arcs:
                continue
            if all(sum((i,j) in arcs for i in t)>=2 for j in set(range(4))-t):
                triangles.add((a,b,c))
        assert len(triangles)==1
        yield arcs,next(iter(triangles))


def payoff(arcs,variant):
    r={}
    for j in MASKS:
        J={i for i in range(4) if j>>i&1}
        vec=[]
        for i in range(4):
            if not J:
                v=F(-1)
            elif len(J)==1:
                a=next(iter(J))
                v=F(0) if a==i else ELL if (a,i) in arcs else F(-1)
            elif i not in J:
                v=F(3,50)
            elif len(J)==2:
                b=next(iter(J-{i}))
                v=F(1,4) if (i,b) in arcs else F(-1)
            else:
                v=F(-1)
            if variant in ('all_low','all_high'):
                factor=(1 if j==1<<i else -1)*(1 if variant=='all_low' else -1)
                v+=factor*RHO
            if variant=='staggered':
                v+=(1 if (j.bit_count()+i+(j>>i&1))%2 else -1)*RHO
            vec.append(v)
        r[j]=vec
    norm={j:tuple(r[j][i]-r[1<<i][i] for i in range(4)) for j in MASKS}
    for j in MASKS:
        for i in range(4):
            if j==0:
                assert norm[j][i]<0
            else:
                J={a for a in range(4) if j>>a&1}
                v=norm[j][i]
                if len(J)==1:
                    a=next(iter(J))
                    if i==a: assert v==0
                    elif (a,i) in arcs: assert 6<=v<=F(31,5)
                    else: assert -F(11,10)<=v<=-F(9,10)
                elif i not in J: assert F(1,50)<=v<=F(1,10)
                elif len(J)==2 and (i,next(iter(J-{i}))) in arcs:
                    assert F(1,5)<=v<=F(3,10)
                else: assert -F(11,10)<=v<=-F(9,10)
    return norm


def eliminate(A):
    for col in range(3):
        k=next(j for j in range(col,3) if A[j][col])
        A[col],A[k]=A[k],A[col]
        d=A[col][col]
        A[col]=[v/d for v in A[col]]
        for j in range(3):
            if j!=col:
                d=A[j][col]
                A[j]=[a-d*b for a,b in zip(A[j],A[col])]
    return tuple(row[-1] for row in A)


def schedule(r,cycle,N):
    # Solve the outsider-free boundary balance directly by rational elimination
    # in z_j=1/q_j; rows are labeled by the actor of the negative singleton.
    eq=[]
    for j in range(3):
        row=[F(0)]*3+[F(1)]
        a,b,i=cycle[j],cycle[(j+1)%3],cycle[(j-1)%3]
        L,m=r[1<<b][i], -r[1<<a][i]
        assert L>m>0
        row[j]=1
        row[(j+1)%3]=-m/L
        eq.append(row)
    recip=eliminate(eq)
    q=tuple(1/a for a in recip)
    assert all(0<p<1 for p in q)
    tape=[]
    for who,goal in zip(cycle,q):
        spent=F(0)
        while spent<goal:
            next_spent=min(goal,F(1,4**N) if not spent else 4*spent)
            conditional=(next_spent-spent)/(1-spent)
            tape.append(tuple(conditional if i==who else F(0) for i in range(4)))
            spent=next_spent
    assert len(tape)<=3*(N+1)
    if N>=1:
        assert min(q)>F(1,4)
        assert len(tape)==3*(N+1)
    return q,tape


def law(p,J,coords):
    return prod(p[i] if J>>i&1 else 1-p[i] for i in coords)


def row_carriers(p,r):
    hs=law(p,0,range(4))
    a=[sum(law(p,J,range(4))*r[J][i] for J in range(1,16)) for i in range(4)]
    security=[]
    for i in range(4):
        others=[j for j in range(4) if j!=i]
        H=[J for J in MASKS if not J>>i&1]
        sv=law(p,0,others)
        absorbed=sum(law(p,J,others)*r[J][i] for J in H if J)
        quitnow=sum(law(p,J,others)*r[J | (1<<i)][i] for J in H)
        security.append((sv,absorbed,quitnow))
    return hs,a,security


def periodic_oracle(r,tape,N):
    # No constructor formulas used for the truthful or deviation values.
    z=[row_carriers(p,r) for p in tape]
    answer=F(0)
    bound=F(3,10*4**N)
    for j in range(len(z)):
        order=z[j:]+z[:j]
        s=F(1); y=[F(0)]*4
        for survive,paid,_ in order:
            y=[a+s*b for a,b in zip(y,paid)]
            s*=survive
        assert 0<=s<1
        y=[a/(1-s) for a in y]
        assert all(a>=0 for a in y)
        for i in range(4):
            s=F(1); b=F(0); candidates=[]
            for _,__,C in order:
                sv,ab,D=C[i]
                candidates.append(b+s*D)
                b+=s*ab
                s*=sv
            # Every player faces at least two positive opponents per period.
            assert 0<=s<1
            never=b/(1-s)
            max_br=max(*candidates,never)
            assert max_br>=y[i]
            answer=max(answer,max_br-y[i])
    assert answer<=bound
    return answer


def main():
    options=argparse.ArgumentParser()
    options.add_argument("--full",action="store_true",help="check all 96 four-player payoff tables at N = 15")
    args=options.parse_args()
    cases=list(all_cases())
    assert len(cases)==24
    t=2*RHO
    alpha=(1-t)/(ELL+t)
    margin=(ELL-t)*(alpha+alpha*alpha)-(1+t)
    assert margin==F(131086,2356225)>0
    # Distinct interval theorem constants at four players.
    loL=F(6); loV=F(9,10); hiC=F(11,10); hiU=F(3,10)
    chi=(F(1,5)+F(9,10))/(F(1,5)+F(9,10)+hiC+F(1,10))
    K=loL+loV-2*(hiU+hiC)
    assert (loL*chi/2-hiC, K-3*hiC, loL-2*hiC)==(F(77,230),F(8,10),F(38,10))
    values={}
    for z,(arcs,cycle) in enumerate(cases):
        for variant in ('midpoint','all_low','all_high','staggered'):
            N=15 if args.full or z==0 else 3
            r=payoff(arcs,variant)
            q, rows=schedule(r,cycle,N)
            regret=periodic_oracle(r,rows,N)
            if variant=='midpoint':
                assert q==(F(51,61),)*3 and regret==F(1,4**(N+1))
                if N==15:
                    assert len(rows)==48 and regret==F(1,4294967296)
            values.setdefault(variant,[]).append(regret*4**N)
    print("PASS 24 labeled orientations with unique qualifying triangle, 96 payoff tables")
    print("48-stage midpoint regret 1/4294967296; outsider coefficient margin",margin)
    print("maximum regret times 4^N by payoff table:",{k:str(max(v)) for k,v in values.items()})

if __name__=='__main__':
    main()
