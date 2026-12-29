#!/usr/bin/env python3
"""Regenerate numerical tables, data, and figures 1–7 from the definitions.

The plot styling is newly drawn; the numerical inputs correspond to the
revised manuscript. All CSV files are UTF-8 with headers.
"""
import csv
from fractions import Fraction
from pathlib import Path
from itertools import groupby
import argparse
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

from josephus import (
    J,K,H,M,M_sigma,V_table,Jq_table,P,thue_morse,word,block,runs,hamming,
    jacobsthal,reset_points,directions,winner,
)

BLUE="#203f72"
GREY="#59616b"
STYLES={"A": dict(facecolor=BLUE,edgecolor=GREY),
        "B": dict(facecolor="white",edgecolor=GREY),
        "T": dict(facecolor="#eeeeee",edgecolor=GREY,hatch="////")}
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,
                     "axes.spines.top":False,"axes.spines.right":False,
                     "pdf.fonttype":42,"svg.fonttype":"none",
                     "hatch.linewidth":.5})


def write_csv(out,name,headers,rows):
    with (out/"data"/f"{name}.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f); w.writerow(headers); w.writerows(rows)


def save(out,name,fig):
    fig.savefig(out/"figures"/f"{name}.pdf",bbox_inches="tight")
    fig.savefig(out/"figures"/f"{name}.png",dpi=180,bbox_inches="tight")
    plt.close(fig)


def ribbon(ax,w,y,x0=0,width=None,height=.68,segments=True,label=False):
    width=len(w) if width is None else width
    unit=width/len(w)
    pos=x0
    for c,n in (runs(w) if segments else [(c,1) for c in w]):
        rect=Rectangle((pos,y-height/2),unit*n,height,linewidth=.45,**STYLES[c])
        ax.add_patch(rect)
        if label and unit*n>.13:
            ax.text(pos+unit*n/2,y,f"{c}: {n}",ha="center",va="center",
                    fontsize=9,color="white" if c=="A" else "black")
        pos+=unit*n


def legend(ax):
    return ax.legend(handles=[Patch(label=c,**STYLES[c]) for c in "ABT"],
                     ncol=3,loc="upper center",bbox_to_anchor=(.5,-.13),frameon=False)


def table_data(out):
    v13=V_table(1,3,4096); v31=V_table(3,1,4096)
    pairs=[("J:H",H,"position"),("J:M",M,"position"),("J:M",M,"D1"),
           ("J:M",M,"center"),("J:M",M,"thue_morse"),("J:M",M,"paperfolding"),
           ("J:K",K,"position"),("J:V1,3",v13.__getitem__,"position"),
           ("J:V3,1",v31.__getitem__,"position")]
    write_csv(out,"table_1",["symbol","meaning"],[
      ("J","Classical Josephus (step 2)"),("H","Row, always left"),("M","Row, alternating L/R"),
      ("K","Reversed classical counting"),("V_a,b","Circular steps a (even), b (odd)"),
      ("A","First rule wins"),("B","Second rule wins"),("T","Tie"),("L/R","Left/right")])
    write_csv(out,"table_2",["n","J","H","M","K","V1_3","J:H","J:M","J:K","J:V1,3"],[
      (n,J(n),H(n),M(n),K(n),v13[n],winner(J(n),H(n),n),
       winner(J(n),M(n),n),winner(J(n),K(n),n),winner(J(n),v13[n],n))
      for n in range(2,18)])
    write_csv(out,"table_3",["criterion","quantity","wins"],[
      ("position","x","greater"),("D1","min(x-1,n-x+1)","smaller"),
      ("center","abs(2*x-n-1)","smaller"),("depth","floor(log2(x))","smaller"),
      ("target","abs(x-alpha*n)","smaller"),("thue_morse","popcount(x) mod 2","greater"),
      ("paperfolding","bit left of the least significant 1","greater")])
    rows=[]
    for duel,f,crit in pairs:
        w=word(J,f,2,4096,crit)
        rows.append((duel,crit,w[:20],",".join(str(n) for _,n in runs(w)[:10])))
    write_csv(out,"table_4",["duel","criterion","w(2)..w(21)","first_10_run_lengths"],rows)


def figure1(out):
    v13=V_table(1,3,63); v31=V_table(3,1,63)
    specs=[("J:H",H,"position"),("J:M",M,"position"),("J:K",K,"position"),
           ("J:V(1,3)",v13.__getitem__,"position"),("J:V(3,1)",v31.__getitem__,"position"),
           ("J:M (P)",M,"paperfolding")]
    fig,ax=plt.subplots(figsize=(10.8,3.25))
    data=[]
    for i,(name,f,crit) in enumerate(specs):
        w=word(J,f,2,63,crit)
        ribbon(ax,w,5-i,2,segments=crit!="paperfolding")
        data.extend((name,crit,n,J(n),f(n),c) for n,c in enumerate(w,2))
    for m in range(1,7):
        ax.axvline(2**m,color="#a4a9ae",lw=.65,zorder=0)
        if m<6:
            ax.text(2**m+2**(m-1),5.57,f"$W_{m}$",ha="center")
    ax.set(xlim=(2,64),ylim=(-.6,5.9),xticks=[2,4,8,16,32,64],
           yticks=range(5,-1,-1),yticklabels=[s[0] for s in specs],xlabel="$n$")
    legend(ax)
    write_csv(out,"figure_1",["duel","criterion","n","J","second_position","winner"],data)
    save(out,"figure_1",fig)


def figure2(out):
    # Circular counting: group eliminations into successive full sweeps of
    # the remaining list; for n=10 the sweep sizes are 5,2,2.
    n=10
    c=list(range(1,n+1)); pos=0; groups=[]
    for size in (5,2,2):
        removed=[]
        for _ in range(size):
            pos=(pos+1)%len(c); removed.append(c.pop(pos))
        groups.append(removed)
    traces=[("J: circular counting, step 2",groups,c[0])]
    c=list(range(1,n+1)); groups=[]
    for d in directions("LR",3):
        oriented=c if d=="L" else c[::-1]
        groups.append(oriented[::2]); c=oriented[1::2]
        if d=="R":c=c[::-1]
    traces.append(("M: row, L/R/L",groups,c[0]))
    assert traces[0][2]==J(n) and traces[1][2]==M(n)
    data=[]; fig,axs=plt.subplots(1,2,figsize=(9,4),sharey=True)
    for ax,(name,groups,survivor) in zip(axs,traces):
        order={}; t=0
        for i,g in enumerate(groups,1):
            ts=list(range(t+1,t+len(g)+1)); t+=len(g)
            data.extend((name,i,tt,x,False) for tt,x in zip(ts,g))
            for tt,x in zip(ts,g):
                order[x]=tt
            ax.plot(g,ts,"o-",color=BLUE,ms=4,lw=1)
            ax.axhline(t+.5,color="#adb3bc",ls="--",lw=.6)
        data.append((name,"",n,survivor,True))
        for x in range(1,n+1):
            ax.vlines(x,0,order.get(x,n),color=BLUE if x==survivor else "#c3c7cd",lw=1)
        ax.plot(survivor,n,"o",color=BLUE,ms=7)
        ax.set(title=name,xlim=(.5,n+.5),xticks=range(1,n+1),
               xlabel=f"Survivor = {survivor}",ylim=(n+.5,0))
    axs[0].set_ylabel("Elimination order")
    fig.tight_layout()
    write_csv(out,"figure_2",["rule","sweep","time","participant","survivor"],data)
    save(out,"figure_2",fig)


def figure3(out):
    fig,axs=plt.subplots(2,1,figsize=(9,5.7),gridspec_kw={"height_ratios":[4,9]})
    data=[]
    specs=[("position, odd m",3,"position","LR"),("position, even m",4,"position","LR"),
           ("D1, m>=2",4,"D1","LR"),("center, m>=2",4,"center","LR")]
    for ax,rows,title in [(axs[0],specs,"(a) Alternating directions"),
                          (axs[1],[(f"m={m}, last {directions('LRR',m)[-1]}",m,"position","LRR")
                                   for m in range(1,10)],"(b) Periodic directions LRR")]:
        labels=[]
        for i,(name,m,crit,pattern) in enumerate(rows):
            s=directions(pattern,m)
            w=block(J,lambda n:M_sigma(n,s),m,crit)
            y=len(rows)-1-i
            ribbon(ax,w,y,width=1,label=ax is axs[0])
            labels.append(name)
            start=0
            for c,length in runs(w):
                data.append((title,m,pattern,crit,start,length,start/2**m,(start+length)/2**m,c))
                start+=length
        ax.set(title=title,xlim=(0,1),ylim=(-.7,len(rows)-.3),yticks=range(len(rows)-1,-1,-1),
               yticklabels=labels,xticks=[0,.125,.25,.5,1],xlabel="$k/2^m$")
    fig.tight_layout()
    write_csv(out,"figure_3",["panel","m","direction_pattern","criterion","k_start","run_length",
                               "normalized_start","normalized_end","winner"],data)
    save(out,"figure_3",fig)


def figure4(out):
    fig,axs=plt.subplots(3,1,figsize=(9,6.1),gridspec_kw={"height_ratios":[1,1,2.2]})
    diff_rows=[]
    for ax,m in zip(axs[:2],[3,4]):
        w=block(J,M,m,"paperfolding")*2
        v=block(J,M,m+1,"paperfolding")
        ribbon(ax,w,1.4,segments=False)
        ribbon(ax,v,.55,segments=False)
        for k,(a,b) in enumerate(zip(w,v)):
            if a!=b:ax.plot(k+.5,-.15,"ks",ms=3)
            diff_rows.append((m,k,a,b,int(a!=b)))
        ax.axvline(2**m,color="black",lw=1)
        ax.set(title=f"m={m}: Hamming distance {hamming(w,v)}",
               xlim=(0,len(v)),ylim=(-.5,2),yticks=[1.4,.55],yticklabels=["$W_m W_m$","$W_{m+1}$"],xticks=[])
    data=[]
    for m in range(1,15):
        s=2**(m+1)
        dp=hamming(block(J,M,m,"paperfolding")*2,block(J,M,m+1,"paperfolding"))
        dt=hamming(block(J,M,m,"thue_morse")*2,block(J,M,m+1,"thue_morse"))
        data.append((m,dp,dt,dp/s,dt/s,2**(-m/2)))
    arr=np.array(data); ax=axs[2]
    ax.plot(arr[:,0],arr[:,3],"o-",ms=4,color=BLUE,label="Paperfolding")
    ax.plot(arr[:,0],arr[:,4],"s",mfc="white",mec=GREY,label="Thue–Morse")
    ax.plot(arr[:,0],arr[:,5],"--",color=BLUE,alpha=.7,label="$2^{-m/2}$")
    ax.axhline(.25,color="#bbb",ls=":"); ax.axhline(.75,color="#bbb",ls=":")
    ax.set(xlabel="$m$",ylabel="$D_m/2^{m+1}$",xticks=range(1,15),ylim=(-.03,.83))
    ax.legend(frameon=False,ncol=3,fontsize=9)
    fig.tight_layout()
    write_csv(out,"figure_4_mismatches",["m","k","Wm_Wm","Wm1","different"],diff_rows)
    write_csv(out,"figure_4_distances",["m","D_paperfolding","D_thue_morse","delta_paperfolding",
                                         "delta_thue_morse","envelope"],data)
    save(out,"figure_4",fig)


def limiting_fraction(alpha):
    if alpha<=.5 or alpha>=.75:return .5
    if alpha<=2/3:return (2-3*alpha)/(2-2*alpha)
    return (3*alpha-2)/(2-2*alpha)


def figure5(out):
    fig=plt.figure(figsize=(9,5.9))
    gs=fig.add_gridspec(2,2,height_ratios=[4,1],width_ratios=[1.2,1])
    a,b=fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1])
    s=np.linspace(0,1,801); boundary=(2*s+1)/(2*s+2)
    left=s<=.5; right=s>=.5
    a.fill_between(s[left],0,boundary[left],color=BLUE)
    a.fill_between(s[right],boundary[right],1,color=BLUE)
    a.plot(s,boundary,color=GREY,lw=1)
    for alpha in (5/8,7/10):a.axhline(alpha,color="#858b92",ls="-.",lw=.7)
    a.scatter([.5],[2/3],facecolors="white",edgecolors=GREY,zorder=5)
    a.set(xlabel="$k/2^m$",ylabel=r"$\alpha$",title="(a) Asymptotic A region",
          xlim=(0,1),ylim=(0,1))
    alpha=np.unique(np.r_[np.linspace(0,1,1001),.5,2/3,.75])
    f=np.array([limiting_fraction(x) for x in alpha])
    b.plot(alpha,f,color=GREY)
    b.scatter([.5,2/3,.75],[.5,0,.5],color=BLUE,s=16)
    b.set(xlabel=r"$\alpha$",ylabel="Limiting A fraction",title="(b) Limiting function",ylim=(-.02,.55))
    c=fig.add_subplot(gs[1,:])
    data=[]
    for y,al in [(1,Fraction(5,8)),(0,Fraction(7,10))]:
        w=block(J,H,12,"target",al)
        ribbon(c,w,y,width=1,label=True)
        start=0
        for letter,l in runs(w):
            data.append((str(al),12,start,l,letter))
            start+=l
    c.set(xlim=(0,1),ylim=(-.5,1.5),yticks=[0,1],yticklabels=["alpha=7/10","alpha=5/8"],xticks=[])
    fig.tight_layout()
    write_csv(out,"figure_5_boundary",["s","asymptotic_alpha"],zip(s,boundary))
    write_csv(out,"figure_5_limit",["alpha","f_alpha"],zip(alpha,f))
    write_csv(out,"figure_5_blocks",["alpha","m","k_start","run_length","winner"],data)
    write_csv(out,"remark_5_2",["alpha","m","run_sequence"],[
        (str(a),12," ".join(f"{c}^{l}" for c,l in runs(block(J,H,12,"target",a))))
        for a in (Fraction(3,5),Fraction(5,8),Fraction(2,3),Fraction(7,10),Fraction(9,10))])
    save(out,"figure_5",fig)


def figure6(out):
    v=V_table(1,3,63); u=V_table(3,1,63)
    fig,axs=plt.subplots(2,2,figsize=(9,6.6))
    n=np.arange(32,64); j=np.array([J(int(x)) for x in n])
    for ax,vals,name,marker in [(axs[0,0],[K(int(x)) for x in n],"K","o"),
                                 (axs[0,1],v[32:64],"V(1,3)","^")]:
        ax.plot(n,j,"o",ms=3,color=BLUE,label="J")
        ax.plot(n,vals,marker,ms=3,mfc="white",mec=GREY,label=name)
        ax.axvline(43,color="#999",ls="--",lw=.7)
        ax.set(xlabel="$n$",ylabel="Final position",title=f"J and {name}, m=5")
        ax.legend(frameon=False)
    n2=np.arange(8,64)
    d13=[J(int(x))-v[x] for x in n2]; d31=[J(int(x))-u[x] for x in n2]
    axs[1,0].plot(n2,d13,"o",color=BLUE,ms=3,label="V(1,3)")
    axs[1,0].plot(n2,d31,"s",mfc="white",mec=GREY,ms=3,label="V(3,1)")
    axs[1,0].set(title="Phase shift: J − V",xlabel="$n$",ylabel="Difference")
    axs[1,0].legend(frameon=False)
    m=np.arange(1,11); ratios=np.array([jacobsthal(int(x))/2**int(x) for x in m])
    axs[1,1].plot(m,ratios,"o-",color=BLUE,ms=4)
    for x,r in zip(m,ratios):
        if x%2==0:axs[1,1].vlines(x,r,r+2.**(-int(x)),color="black",lw=2)
    axs[1,1].axhline(1/3,color="#999",ls="--")
    axs[1,1].set(title="Normalized Jacobsthal boundaries",xlabel="$m$",ylabel="$a_m/2^m$",xticks=m)
    fig.tight_layout()
    write_csv(out,"figure_6_positions",["n","J","K","V1_3","V3_1"],
              [(n,J(n),K(n),v[n],u[n]) for n in range(8,64)])
    write_csv(out,"figure_6_boundaries",["m","a_m","ratio","tie_width_J_K"],
              [(int(x),jacobsthal(int(x)),r,2.**(-int(x)) if x%2==0 else 0) for x,r in zip(m,ratios)])
    save(out,"figure_6",fig)


def figure7(out):
    N=2**22
    values={q:np.asarray(Jq_table(q,N),dtype=np.int32) for q in (2,3,4)}
    fig,ax=plt.subplots(figsize=(9,3.4))
    sampled=np.unique(np.geomspace(2**6,N,4096).astype(np.int64))
    rows=[]; obs=[]
    for p,q,style in [(2,3,"-"),(3,4,"--")]:
        w=np.sign(values[p][2:]-values[q][2:])
        ids=np.arange(2,N+1,dtype=np.int64)
        F=np.cumsum(w==1,dtype=np.int64)
        fraction=F/(ids-1)
        # CSV captures every point plotted; statistics use every n.
        ax.plot(np.log2(sampled),fraction[sampled-2],style,color=BLUE if p==2 else GREY,
                lw=1.1,label=f"$J_{p}:J_{q}$")
        rows.extend((p,q,int(n),int(F[n-2]),float(fraction[n-2]),float(np.log2(n))) for n in sampled)
        w0=w[:2**18-1]
        starts=np.maximum.accumulate(np.where(np.r_[True,w0[1:]!=w0[:-1]],np.arange(2,2**18+1),2))
        lens=np.maximum.accumulate(np.where(w0!=0,np.arange(2,2**18+1)-starts+1,0))
        ratios=[(e,int(lens[2**e-2]),float(lens[2**e-2]/2**e)) for e in range(8,19)]
        text="".join(np.array(["B","T","A"])[w0[:20]+1])
        first_runs=[int(n) for _,n in runs("".join(np.array(["B","T","A"])[w0[:1000]+1]))[:23]]
        stats=dict(p=p,q=q,ties_through_2_18=int(np.count_nonzero(w0==0)),
                   min_longest_run_ratio=min(x[2] for x in ratios),
                   max_longest_run_ratio=max(x[2] for x in ratios),
                   frequency_min_2_14_to_2_22=float(fraction[2**14-2:].min()),
                   frequency_max_2_14_to_2_22=float(fraction[2**14-2:].max()),
                   prefix=text,first_run_lengths=first_runs)
        obs.append(stats)
        write_csv(out,f"section_7_runs_{p}_{q}",["e","longest_A_or_B_run","L_over_2_to_e"],ratios)
    ax.set(xlabel=r"$\log_2 N$",ylabel="Fraction of A in [2,N]",ylim=(.3,.7),xlim=(6,22))
    ax.legend(frameon=False,ncol=2)
    fig.tight_layout()
    write_csv(out,"figure_7",["p","q","N","A_count","A_fraction","log2_N"],rows)
    for q in (3,4):
        rs=np.flatnonzero(values[q][2:]!=values[q][1:-1]+q)+2
        write_csv(out,f"section_7_resets_q{q}",["n","Jq_at_reset"],[(int(n),int(values[q][n])) for n in rs if n<=2**20])
    # Values explicitly reported in Section 7.
    assert all(x["ties_through_2_18"] == 12 for x in obs)
    assert round(min(x["min_longest_run_ratio"] for x in obs),3) == .127
    assert round(max(x["max_longest_run_ratio"] for x in obs),3) == .317
    assert round(obs[0]["frequency_min_2_14_to_2_22"],3) == .415
    assert round(obs[0]["frequency_max_2_14_to_2_22"],3) == .621
    assert [x["prefix"] for x in obs] == ["BATBAABAATBBAABBBBBA","ATBABAATBBAABBAAAAAB"]
    assert obs[0]["first_run_lengths"] == [1,1,1,1,2,1,2,1,2,2,5,9,1,1,15,17,6,12,1,22,23,30,59]
    (out/"data"/"section_7_observations.json").write_text(json.dumps(obs,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(obs,indent=2))
    save(out,"figure_7",fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=Path("results"))
    args=p.parse_args(); out=args.output
    for folder in ("data","figures"):(out/folder).mkdir(parents=True,exist_ok=True)
    table_data(out)
    for i,f in enumerate([figure1,figure2,figure3,figure4,figure5,figure6,figure7],1):
        f(out); print(f"Created figure {i} and data",flush=True)


if __name__=="__main__":
    main()
