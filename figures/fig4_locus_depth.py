import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import os
import sys
"""Figure 4: per-base depth at C2-CFB, CD46, HLA-A and HLA-DRB1 in P108 (alt-free capture) and P110 (ALT-bearing capture).
Usage: fig4_locus_depth.py <supplementary data dir> <out dir> [capture BED, default bed/CKD_SU_V6_no_alt.bed]
Reads Supplementary Data 4 (per-base depth tracks) only."""
import gzip, collections
def supp(D, n, stem):
    """Supplementary Data n, under its submission name or its earlier 'Additional file' name."""
    import glob, os
    for p in (f"Supplementary_Data_{n}_{stem}", f"Additional_file_{n}_{stem}"):
        hit = glob.glob(os.path.join(D, p + "*"))
        if hit: return hit[0]
    raise SystemExit(f"Supplementary Data {n} ({stem}) not found in {D}")
D, OUT = sys.argv[1], sys.argv[2]
BEDF = sys.argv[3] if len(sys.argv) > 3 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bed", "CKD_SU_V6_no_alt.bed")
REGION = {"MHC_C2_CFB": "C2-CFB, MHC class III", "CD46_control": "CD46, control locus", "HLA_A": "HLA-A", "HLA_DRB1": "HLA-DRB1"}
SAMPLE = {"altfree": "P108", "altref": "P110"}
TRACK = collections.defaultdict(list)
with gzip.open(supp(D, 4, ""), "rt") as fh:
    next(fh)
    for l in fh:
        reg, c, pos, code, _, dp = l.rstrip("\n").split("\t"); TRACK[(reg, code)].append((int(pos), int(dp)))
BLUE="#1F6FEB"; ORANGE="#D1651A"; INK="#1a1a1a"; MUTED="#6b6b6b"; GREY="#c8c8c8"; TGT="#9fb3c8"
def depth(tag,lbl):
    a=np.array(sorted(TRACK[(REGION[tag],SAMPLE[lbl])]),dtype=np.int64)
    return a[:,0],a[:,1].astype(float)
def binned(x,y,bp=100):
    n=(len(x)//bp)*bp
    return x[:n].reshape(-1,bp).mean(1), y[:n].reshape(-1,bp).mean(1)
BED=[l.split('\t') for l in open(BEDF) if l.strip() and not l.startswith(("#","track"))]
BED=[(f[0],int(f[1]),int(f[2])) for f in BED]
def targets(c,s,e): return [(max(s,a),min(e,b)) for cc,a,b in BED if cc==c and a<e and b>s]
GENES={'C2':('chr6',31897784,31945673),'CFB':('chr6',31945649,31952086),
       'CD46':('chr1',207752036,207795513),'HLA-A':('chr6',29941259,29949572),
       'HLA-DRB1':('chr6',32577901,32589848)}
LOCI=[('MHC_C2_CFB','chr6',31877000,31972000,['C2','CFB'],
       'a   MHC class III — C2 and CFB (complement)'),
      ('CD46_control','chr1',207732000,207815000,['CD46'],
       'b   CD46 (complement regulator, chr1) — control locus, same two samples')]
SMALL=[('HLA_A','chr6',29921000,29970000,'HLA-A'),('HLA_DRB1','chr6',32557000,32610000,'HLA-DRB1')]
ymax=0
for tag,_,_,_,_,_ in LOCI:
    for lbl in('altfree','altref'):
        ymax=max(ymax,binned(*depth(tag,lbl))[1].max())
ymax=int(np.ceil(ymax/10.)*10)
fig=plt.figure(figsize=(6.69,7.4))
gs=fig.add_gridspec(9,2,height_ratios=[1,1,.46,.30,1,1,.46,.30,.92],hspace=.12,wspace=.24,
                    left=.115,right=.985,top=.962,bottom=.062)
def track(ax,tag,lbl,color,s,e,name,xticks=False,c=None):
    x,y=binned(*depth(tag,lbl))
    ax.fill_between(x,0,y,color=color,linewidth=0,zorder=3)
    ax.set_xlim(s,e); ax.set_ylim(0,ymax*1.22); ax.set_yticks([0,ymax])
    ax.tick_params(labelsize=6,length=2,colors=MUTED,pad=1.5)
    for sp in('top','right'): ax.spines[sp].set_visible(False)
    for sp in('left','bottom'): ax.spines[sp].set_color(GREY)
    ax.set_ylabel("depth (×)",fontsize=6,color=MUTED,labelpad=2)
    ax.text(.012,.90,name,transform=ax.transAxes,fontsize=6.8,color=color,
            fontweight='bold',ha='left',va='center',zorder=6,
            bbox=dict(boxstyle='square,pad=0.22',fc='white',ec='none',alpha=.86))
    if xticks:
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v,_: f"{v/1e6:.2f}"))
        ax.text(1.0,-.46,f"{c} (Mb)",transform=ax.transAxes,fontsize=6.2,
                color=MUTED,ha='right',va='top')
    else: ax.set_xticklabels([])
def annot(ax,c,s,e,gl):
    ax.set_xlim(s,e); ax.set_ylim(0,1); ax.axis('off')
    for a,b in targets(c,s,e):
        ax.add_patch(Rectangle((a,.62),b-a,.26,facecolor=TGT,edgecolor='none'))
    ax.text(s-(e-s)*.010,.75,"capture target",fontsize=5.6,color=MUTED,ha='right',va='center')
    gap=(e-s)*.0016
    for i,g in enumerate(gl):
        _,a,b=GENES[g]
        ax.add_patch(Rectangle((a+gap,.16),max(b-a-2*gap,(e-s)*.002),.24,
                               facecolor=INK,edgecolor='none'))
        ax.text((a+b)/2,-.06,g,fontsize=6.8,color=INK,ha='center',va='top',style='italic')
for i,(tag,c,s,e,gl,title) in enumerate(LOCI):
    r=i*4
    a1=fig.add_subplot(gs[r,:]); a2=fig.add_subplot(gs[r+1,:]); a3=fig.add_subplot(gs[r+2,:])
    a1.set_title(title,fontsize=7.8,color=INK,loc='left',pad=4,fontweight='bold')
    track(a1,tag,'altfree',BLUE,s,e,"alt-free capture reference (P108)")
    track(a2,tag,'altref',ORANGE,s,e,"ALT-bearing capture reference (P110)",xticks=True,c=c)
    annot(a3,c,s,e,gl)
for j,(tag,c,s,e,g) in enumerate(SMALL):
    ax=fig.add_subplot(gs[8,j])
    xb,yb=binned(*depth(tag,'altfree'),bp=200); xo,yo=binned(*depth(tag,'altref'),bp=200)
    ax.fill_between(xb,0,yb,color=BLUE,linewidth=0,zorder=2)
    ax.fill_between(xo,0,yo,color=ORANGE,linewidth=0,zorder=3)
    ax.plot(xb,yb,color=BLUE,lw=.6,zorder=4)
    for ta,tb in targets(c,s,e):
        ax.axvspan(ta,tb,ymin=0,ymax=1,color=TGT,alpha=.22,lw=0,zorder=1)
    _,ga,gb=GENES[g]
    ax.plot([ga,gb],[ymax*1.06]*2,color=INK,lw=2.2,solid_capstyle='butt',zorder=5)
    ax.set_xlim(s,e); ax.set_ylim(0,ymax*1.32); ax.set_yticks([0,ymax])
    ax.tick_params(labelsize=5.8,length=2,colors=MUTED,pad=1.5)
    for sp in('top','right'): ax.spines[sp].set_visible(False)
    for sp in('left','bottom'): ax.spines[sp].set_color(GREY)
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v,_: f"{v/1e6:.2f}"))
    ax.set_xlabel(f"{c} (Mb)",fontsize=6.2,color=MUTED,labelpad=2)
    ax.text(.5,.99,g,transform=ax.transAxes,fontsize=6.8,color=INK,ha='center',
            va='top',style='italic',zorder=6,
            bbox=dict(boxstyle='square,pad=0.22',fc='white',ec='none',alpha=.86))
    if j==0:
        ax.set_ylabel("depth (×)",fontsize=6,color=MUTED,labelpad=2)
        ax.set_title("c   the same loss elsewhere in the MHC",fontsize=7.8,color=INK,
                     loc='left',pad=4,fontweight='bold')
fig.savefig(os.path.join(OUT,"Figure4.pdf"),dpi=300)
fig.savefig(os.path.join(OUT,"Figure4.png"),dpi=300)
print("ok, ymax =",ymax)
