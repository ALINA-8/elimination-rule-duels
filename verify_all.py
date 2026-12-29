#!/usr/bin/env python3
"""Finite computational checks accompanying the manuscript; not proofs.

Run python verify_all.py for the published parameter ranges, or --quick
for a smoke test. Explicit AssertionError checks are active even with -O.
"""
import argparse
from fractions import Fraction
from itertools import product, groupby
from math import lcm
import time
import numpy as np

from josephus import (
    J, K, H, M, M_sigma, directions, row_sim, circle_sim, Jq_table, V_table,
    P, thue_morse, D1, rho, word, block, runs, hamming, jacobsthal,
    reset_points, periodic_automaton,
)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def report(label, detail=""):
    print(f"PASS {label}: {detail}", flush=True)


def check_rules(quick):
    nmax = 100 if quick else 1500
    nvar = 150 if quick else 2500
    for q in range(1, 9):
        table = Jq_table(q, nmax)
        for n in range(1, nmax + 1):
            require(table[n] == circle_sim(n, lambda r: q), ("Jq", q, n))
            if q == 2:
                require(table[n] == J(n), ("J", n))
    for n in range(1, nvar + 1):
        m = n.bit_length() - 1
        require(K(n) == circle_sim(n, lambda r: 2, reverse=True), ("K", n))
        require(H(n) == row_sim(n, "L" * m), ("H", n))
        require(M(n) == row_sim(n, directions("LR", m)), ("M", n))
        if n >= 2:
            require(M(n) == 2 * (n // 2 + 1 - M(n // 2)), ("3.2", n))
    pairs = ((1, 3), (3, 1), (2, 3), (3, 2), (1, 1), (2, 2))
    for a, b in pairs:
        table = V_table(a, b, nvar)
        for n in range(1, nvar + 1):
            require(table[n] == circle_sim(n, lambda r: a if r % 2 == 0 else b),
                    ("V", a, b, n))
    report("rules (2.1), Cor. 3.2",
           f"direct Jq q=1..8, n<={nmax}; K,H,M,V (six step pairs), n<={nvar}")


def check_lemmas(quick):
    nmax=30 if quick else 100
    for n in range(2,nmax+1):
        x=np.arange(1,n+1)
        for a in x:
            reflected=n+1-a
            dref=n+2-a
            r=np.abs(2*x-n-1); d=np.minimum(x-1,n-x+1)
            require(np.array_equal(r<rho(int(a),n),(x>min(a,reflected))&(x<max(a,reflected))),
                    ("2.2a",n,a))
            require(np.array_equal(r==rho(int(a),n),(x==a)|(x==reflected)),("2.2a equal",n,a))
            require(np.array_equal(d>D1(int(a),n),(x>min(a,dref))&(x<max(a,dref))),
                    ("2.2b",n,a))
            require(np.array_equal(d==D1(int(a),n),(x==a)|(x==dref)),("2.2b equal",n,a))
    mmax=6 if quick else 11
    for m in range(1,mmax+1):
        k=np.arange(1<<m)
        for mask in range(1<<m):
            delta=k-(mask&~k)
            if mask:
                require(np.array_equal(np.sign(delta),np.where(k>=1<<(mask.bit_length()-1),1,-1)),
                        ("2.3",m,mask))
            else:
                require(np.array_equal(delta,k),("2.3 zero",m))
    report("Lemmas 2.2–2.3",f"n<={nmax}, all m-bit masks m<={mmax}")


def row_tree(people, bit=1, mask=0):
    """Share prefixes of direct list eliminations; each branch is L or R."""
    if len(people) == 1:
        yield mask, people[0]
    else:
        yield from row_tree(people[1::2], bit << 1, mask | bit)
        yield from row_tree(people[::-1][1::2][::-1], bit << 1, mask)


def check_row_sim(quick):
    nmax = (1 << (6 if quick else 10)) - 1
    count = 0
    for n in range(2, nmax + 1):
        m = n.bit_length() - 1
        k = n - (1 << m)
        for mask, survivor in row_tree(list(range(1, n + 1))):
            require(survivor == 1 + (k | mask), ("3.1", n, mask))
            require(survivor == (1 << m) - ((((1 << m) - 1) ^ mask) & ~k),
                    ("3.1 complement", n, mask))
            count += 1
    report("Theorem 3.1", f"{count:,} effective direction prefixes, n<={nmax}")


def signs_word(s):
    return "".join(np.array(["B", "T", "A"])[s + 1])


def check_dyadic(quick):
    mmax = 6 if quick else 11
    digital_max = 5 if quick else 10
    max_x = 1 << (mmax + 1)
    pf = np.array([0] + [P(x) for x in range(1, max_x + 1)], dtype=np.int8)
    tm = np.array([thue_morse(x) for x in range(max_x + 1)], dtype=np.int8)
    previous = {}
    counts = [0, 0, 0]
    for m in range(1, mmax + 1):
        size = 1 << m
        h = size // 2
        k = np.arange(size, dtype=np.int32)
        n = size + k
        j = 2 * k + 1
        cur = {}
        for mask in range(size):
            y = 1 + (k | mask)
            actual = np.sign(j - y)
            if mask:
                b = 1 << (mask.bit_length() - 1)
                expected = np.where(k < b, -1, 1)
            else:
                expected = np.where(k == 0, 0, 1)
            require(np.array_equal(actual, expected), ("3.3", m, mask))
            counts[0] += 1
            if mask & 1:
                wc = np.sign(np.abs(2*y-n-1) - np.abs(2*j-n-1))
                wd = np.sign(np.minimum(y-1,n-y+1) - np.minimum(j-1,n-j+1))
                if mask != size - 1:
                    last = (mask >> (m-1)) & 1
                    mu = max(t for t in range(m-1) if ((mask >> t) & 1) != last)
                    q = 1 << mu
                    expected = np.where((k < q) | (k >= h), -1, 1)
                    require(np.array_equal(wc, expected) and np.array_equal(wd, -expected),
                            ("3.8a", m, mask))
                else:
                    expected = np.where(k == 0, 0, np.where(k < h, 1, -1))
                    expected_d = np.where(k == 0, 1, np.where(k == 1, 0,
                                             np.where(k < h, -1, 1)))
                    require(np.array_equal(wc, expected) and np.array_equal(wd, expected_d),
                            ("3.8b", m, mask))
                counts[1] += 1
            if m <= digital_max + 1:
                paper = np.sign(pf[j] - pf[y])
                morse = np.sign(tm[j] - tm[y])
                if mask & 1:
                    require(np.all(np.count_nonzero(morse.reshape(-1,2) == 0, axis=1) == 1),
                            ("4.1", m, mask))
                if m > 1:
                    oldmask = mask & (h - 1)
                    paper0, morse0 = previous[oldmask]
                    dp = np.count_nonzero(paper != np.tile(paper0, 2))
                    dt = np.count_nonzero(morse != np.tile(morse0, 2))
                    last = bool(mask & h)
                    second_last = bool(mask & (h // 2))
                    ell = (oldmask & (h//2 - 1)).bit_count()
                    expected_dp = (1 + last) * (not second_last) * (1 << ell)
                    require(dp == expected_dp, ("4.2", m-1, mask, dp, expected_dp))
                    require(dp * (1 << ((m-1) - oldmask.bit_count())) <= size,
                            ("4.2 normalized bound", m-1, mask))
                    if mask & 1:
                        c = 1 << (oldmask.bit_count()-1)
                        hh = h//2
                        expected_dt = 3*hh-c if last else hh+c
                        require(dt == expected_dt, ("4.4", m-1, mask, dt, expected_dt))
                    counts[2] += 1
                cur[mask] = (paper, morse)
        previous = cur
    report("Theorems 3.3, 3.8", f"{counts[0]:,}, {counts[1]:,} blocks; m<={mmax}")
    report("Prop. 4.1, Theorems 4.2 & 4.4",
           f"{counts[2]:,} successive-block comparisons; m<={digital_max} in D_m")

    for prefix, period in (("", "L"), ("", "LR"), ("", "LRR"), ("RR", "LRL"), ("LR", "R")):
        for n in range(2, 1000 if quick else 20000):
            m = n.bit_length()-1
            s = (prefix + directions(period, m))[:m]
            actual = word(J, lambda x: M_sigma(x,s), n, n)
            require(periodic_automaton(n,prefix,period) == actual, ("3.6", prefix, period,n))
            if m >= 2:
                nm = (1 << m) + (1 << (m-1)) - 1
                require((word(J,lambda x:M_sigma(x,s),nm,nm)=="B") == (s[m-1]=="L"),
                        ("3.6 recovery",m,s))
    report("Theorem 3.6 examples", "finite checks of the constructed periodic-direction DFA and recovery")
    # Corollaries 4.3 and 4.5: printed distances, calculated independently.
    expected=[2,5,6,22,20,92,72,376,272,1520,1056,6112,4160]
    for m,dt in enumerate(expected,1):
        require(hamming(block(J,M,m,"thue_morse")*2,block(J,M,m+1,"thue_morse"))==dt,
                ("4.5",m))
        dp=0 if m%2 else 1<<(m//2+1)
        require(hamming(block(J,M,m,"paperfolding")*2,block(J,M,m+1,"paperfolding"))==dp,
                ("4.3",m))
    report("Corollaries 4.3 & 4.5", "first 13 exact distances for alternating directions")


def check_targets(quick):
    mmax = 5 if quick else 9
    base = {Fraction(a,b) for b in range(2, 16 if quick else 41) for a in range(1,b)}
    tie_grid = {Fraction(J(n)+H(n), 2*n) for n in range(2,512)}
    near = {a+Fraction(i,100000) for a in (Fraction(1,2),Fraction(2,3),Fraction(3,4))
            for i in (-1,0,1)}
    all_values = {a for a in base | tie_grid | near if 0<a<1}
    count = 0
    for m in range(1,mmax+1):
        size = 1<<m
        h = size//2
        k = np.arange(size,dtype=np.int64)
        n = size+k
        j = 2*k+1
        for alpha in all_values:
            a,b = alpha.numerator,alpha.denominator
            actual = np.sign(np.abs(b*size-a*n)-np.abs(b*j-a*n))
            star = ((2*alpha-1)*size-1)/(2-2*alpha)
            num,den=star.numerator,star.denominator
            floor=num//den
            ceil=-((-num)//den)
            if star<h-1:
                x=max(0,floor+1); y=h-x; z=h
            elif star<=h:
                x=size; y=z=0
            else:
                x=h; y=min(h,ceil-h); z=h-y
            expected=np.concatenate((np.full(x,-1),np.ones(y),np.full(z,-1)))
            if den==1 and 0<=num<size:
                expected[num]=0
            require(np.array_equal(actual,expected), ("5.1",m,str(alpha),x,y,z))
            count+=1
    report("Theorem 5.1", f"{len(all_values)} distinct exact rational targets, {count} (m,alpha) pairs")
    examples = {Fraction(3,5):[("B",1023),("A",1025),("B",2048)],
                Fraction(5,8):[("B",1364),("T",1),("A",683),("B",2048)],
                Fraction(2,3):[("B",2047),("A",1),("B",2048)],
                Fraction(7,10):[("B",2048),("A",681),("T",1),("B",1366)],
                Fraction(9,10):[("B",2048),("A",2048)]}
    for alpha, expected in examples.items():
        require(runs(block(J,H,12,"target",alpha))==expected,("5.2",alpha))
    report("Remark 5.2", "five exact run-length examples at m=12")


def check_jacobsthal(quick):
    mmax = 9 if quick else 17
    N = (1 << (mmax+1))-1
    v = V_table(1,3,N); u = V_table(3,1,N)
    expected_resets = [jacobsthal(j) for j in range(3,mmax+3)
                       if jacobsthal(j)<=N]
    require(reset_points(v,lambda n:1 if n%2==0 else 3)==expected_resets,"6.3 resets")
    for j,start in enumerate(expected_resets,3):
        c = 2 if j%2 else 1
        for n in range(start,min(jacobsthal(j+1),N+1)):
            t=n-start
            require(v[n]==c+2*t-(t%2),("6.3a",n))
    for m in range(1,mmax+1):
        size=1<<m; a=jacobsthal(m)
        expected="B"*a+("T" if m%2==0 else "")+"A"*(size-a-(m%2==0))
        require(block(J,K,m)==expected,("6.1a",m))
        require(block(J,K,m,"D1")==expected.translate(str.maketrans("AB","BA")),("6.1b",m))
        if m>=2:
            require(block(J,K,m,"depth")=="A"*(size//4)+"T"*(size//4)+"B"*(size//2),("6.2",m))
        require(block(J,v.__getitem__,m)=="B"*a+"A"*jacobsthal(m+1),("6.3b",m))
        for n in range(size,size*2):
            require(u[n]==J(n)+(n%2==0),("6.5",n))
            # Corollary 6.4: lexicographic finite-state comparison to 0101...
            tail=bin(n)[3:]
            pattern=("01"*((m+1)//2))[:m]
            outcome="B" if tail<pattern or (tail==pattern and m%2) else "A"
            require((J(n)<v[n])==(outcome=="B"),("6.4",n))
    report("Theorem 6.1, Prop. 6.2, Theorem 6.3, Cor. 6.4, Prop. 6.5",f"all n<={N}")


def table_checks():
    # Table 2: transcribed printed survivor rows, n=2,...,17.
    v = V_table(1,3,17)
    printed = {
        J: [1,3,1,3,5,7,1,3,5,7,9,11,13,15,1,3],
        H: [2,2,4,4,4,4,8,8,8,8,8,8,8,8,16,16],
        M: [2,2,2,2,4,4,6,6,8,8,6,6,8,8,6,6],
        K: [2,1,4,3,2,1,8,7,6,5,4,3,2,1,16,15],
        v.__getitem__: [2,2,3,1,2,5,6,9,10,2,3,6,7,10,11,14],
    }
    for rule, values in printed.items():
        require([rule(n) for n in range(2,18)]==values,("Table 2",rule))
    v13=V_table(1,3,4096); v31=V_table(3,1,4096)
    printed_words = [
      (H,"position","BABBAABBBBAAAABBBBBB",[1,1,2,2,4,4,8,8,16,16]),
      (M,"position","BABAAABBBBAAAABBBBAA",[1,1,1,3,4,4,4,12,16,16]),
      (M,"D1","ATABAAAABBAAAAAAAABB",[1,1,1,1,4,2,8,4,16,8]),
      (M,"center","TBBABBBBAABBBBBBBBAA",[1,2,1,4,2,8,4,16,8,32]),
      (M,"thue_morse","TBTBBTATBTTATBATBTTA",[1,1,1,2,1,1,1,1,2,1]),
      (M,"paperfolding","TATATABTTABTTABTTABT",[1,1,1,1,1,1,1,2,1,1]),
      (K,"position","BABTAABBBAAAAABBBBBT",[1,1,1,1,2,3,5,5,1,10]),
      (v13.__getitem__,"position","BABAAABBBAAAAABBBBBA",[1,1,1,3,3,5,5,11,11,21]),
      (v31.__getitem__,"position","BTBTBTBTBTBTBTBTBTBT",[1]*10),
    ]
    for rule,crit,prefix,lengths in printed_words:
        w=word(J,rule,2,4096,crit)
        require(w[:20]==prefix,("Table 4 prefix",prefix,w[:20]))
        require([length for _,length in runs(w)[:10]]==lengths,("Table 4 runs",crit))
    report("Tables 2 & 4", "printed survivor values, all nine word prefixes and run sequences")


def check_constant_steps(quick):
    N=1<<(14 if quick else 20)
    arrays={}
    for q in range(1,13):
        a=np.asarray(Jq_table(q,N),dtype=np.int32)
        if q<=10:
            arrays[q]=a
        rs=np.flatnonzero(a[2:] != a[1:-1]+q)+2
        if q==1:
            require(len(rs)==0,"J1 resets")
            continue
        # C_j description before Prop. 7.2.
        C=1; predicted=set()
        while C<=(q-1)*N:
            if C>q-1:
                predicted.add((C+q-2)//(q-1))
            C=(q*C+q-2)//(q-1)
        require(list(rs)==sorted(predicted),("7.2 C_j",q))
        for x,y in zip(rs,rs[1:]):
            if x>=q-1:
                v=int(a[x])
                require(1<=v<=q-1 and y==x+(x-v)//(q-1)+1,("7.2 next",q,x))
    report("Prop. 7.2",f"all reset points q=1..12, n<={N}")

    T=1<<(10 if quick else 16)
    ties={q:np.asarray(Jq_table(q,T),dtype=np.int32) for q in range(1,41)}
    ids=np.arange(2,T+1)
    for p in range(1,41):
        for q in range(p+1,41):
            same=ties[p][2:]==ties[q][2:]
            both=same[:-1]&same[1:]
            require(np.array_equal(both,same[:-1]&((q-p)%(ids[1:])==0)),("7.3",p,q))
            first=np.flatnonzero(~same)
            ell=int(first[0]) if len(first) else len(same)
            require((q-p)%lcm(*range(2,ell+2))==0,("7.3 initial",p,q))
            if ell<len(same):
                require((q-p)%(ell+2)!=0,("7.3 maximal",p,q))
    report("Prop. 7.3",f"all 780 pairs 1<=p<q<=40, 2<=n<={T}")

    ids=np.arange(2,N+1,dtype=np.int64)
    count=0
    for p in range(1,10):
        for q in range(p+1,11):
            c=2*p+2*q+1
            w=np.sign(arrays[p][2:]-arrays[q][2:])
            starts=np.maximum.accumulate(np.where(np.r_[True,w[1:]!=w[:-1]],ids,2))
            length=np.where(w!=0,ids-starts+1,0)
            longest=np.maximum.accumulate(length)
            off=4*c-2
            require(np.all(8*c*longest[off:]>=ids[off:]),("7.4",p,q))
            count+=len(ids[off:])
    report("Theorem 7.4",f"{count:,} finite (p,q,N) checks; q<=10, N<={N}")
    print("NOTE Theorems 3.6, 4.2/4.4 limits, 7.3(d), 7.4 and 7.6 require proofs for infinite claims.",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick",action="store_true",help="smaller finite test ranges")
    args=parser.parse_args()
    t0=time.perf_counter()
    check_rules(args.quick)
    check_lemmas(args.quick)
    check_row_sim(args.quick)
    check_dyadic(args.quick)
    check_targets(args.quick)
    check_jacobsthal(args.quick)
    table_checks()
    check_constant_steps(args.quick)
    print(f"All finite checks passed ({'quick' if args.quick else 'full'}, {time.perf_counter()-t0:.1f}s).")

if __name__=="__main__":
    main()
