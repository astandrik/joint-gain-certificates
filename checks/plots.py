"""Rebuild the four vector figures with Matplotlib. Render in the original physical dimensions."""
import csv, os, sys
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from transport import crossing, value
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter
# Pin numeric layout settings here so the plotting scripts need only Matplotlib.
mpl.rcParams.update({
    'font.sans-serif': ['Helvetica Neue','Helvetica','Arial','TeX Gyre Heros','Nimbus Sans','Liberation Sans','DejaVu Sans'],
    'font.serif': ['STIXGeneral','Times New Roman','DejaVu Serif'],
    'figure.dpi': 200, 'savefig.dpi': 600, 'axes.axisbelow': True,
    'axes.grid.axis': 'y', 'axes.grid': True, 'grid.linewidth': .4, 'grid.color': '#D9D9D9',
    'lines.linewidth': 1.2, 'lines.markersize': 3.5,
})
for axis in ('xtick','ytick'):
    mpl.rcParams[axis+'.major.size']=2.5
    mpl.rcParams[axis+'.major.width']=.6
mpl.rcParams.update({'font.size':8,'axes.labelsize':8,'xtick.labelsize':7.4,'ytick.labelsize':7.4,
                     'axes.edgecolor':'#536974','axes.linewidth':0.65,'axes.labelcolor':'#193446',
                     'text.color':'#193446','xtick.color':'#193446','ytick.color':'#193446',
                     'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'path',
                     'mathtext.fontset':'stix','svg.hashsalt':'threshold-chains'})
blue='#0069a5'
warm='#bf4b1c'
ink='#18364c'
teal='#087964'
width=5.5
base=Path(__file__).resolve().parents[1]
out=Path(sys.argv[1])
out.mkdir(parents=True,exist_ok=True)


def export(fig,name):
    for extension in ('pdf','svg'):
        fig.savefig(out / (name+'.'+extension),format=extension)
    plt.close(fig)


def compression():
    fig,ax=plt.subplots(1,2,figsize=(width,2.26),layout=None)
    fig.set_layout_engine(None)
    fig.subplots_adjust(left=.105,right=.97,top=.883,bottom=.208,wspace=.50)
    a,b=ax
    N=3
    h=1/(N+1)
    x=np.linspace(0,1,201)
    y=np.minimum(1,x+h)
    z=np.maximum(0,x-h)
    a.fill_between(x,z,y,color='#e2ebef')
    for j in range(N):
        a.add_patch(plt.Rectangle((j*h,j*h),h,h,fc=teal,ec='white',lw=.8,alpha=.89))
    a.plot(x,y,color=blue,lw=1.35)
    a.plot(x,z,color=warm,lw=1.35)
    a.plot([0,0],[0,h],color=blue,lw=1.35,clip_on=False,zorder=4)
    a.plot([1,1],[1-h,1],color=warm,lw=1.35,clip_on=False)
    a.text(.17,.74,'Control',color=blue,fontsize=7.7)
    a.text(.73,.195,'Test',color=warm,fontsize=7.7)
    a.set(xlim=(0,1),ylim=(0,1.03),xticks=[0,.25,.5,.75,1],yticks=[0,.25,.5,.75,1],
          xlabel='Threshold',ylabel='Cumulative probability')
    a.set_xticklabels(['0','.25','.5','.75','1'])
    a.set_yticklabels(['0','.25','.5','.75','1'])
    n=np.arange(1,21)
    b.set_axisbelow(True)
    b.grid(axis='y',color='#dce4e7',lw=.55)
    b.plot(n,1/(n+1),'-o',lw=1.35,ms=3,color=ink)
    b.scatter([3],[.25],color=teal,edgecolor='white',s=31,zorder=4)
    b.annotate('3 segments, 25%',(3,.25),(4.4,.36),fontsize=7.8,color=teal,
               arrowprops=dict(arrowstyle='-',color=teal,lw=.7))
    b.set(xlim=(.55,20.4),ylim=(0,.52),xticks=[1,5,10,15,20],yticks=[0,.1,.2,.3,.4,.5],
          xlabel='Number of segments',ylabel=r'Maximum loss / $[(1-\rho)M]$')
    b.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    for a,label in zip(ax,['(a)','(b)']):
        a.text(-.23,1.07,label,transform=a.transAxes,fontweight='bold')
    export(fig,'compression')


def sensitivity():
    paths=defaultdict(list)
    with (base/'results/slopes.csv').open() as f:
        for row in csv.DictReader(f):
            paths[row['cost'],int(row['trial'])].append([int(row['slope']),F(row['weight'])])
    def plans(kind,omit=0):
        return [(1,paths[kind,j]) for j in (4,5,6) if j!=omit]
    def coords(pp,limit):
        cuts={F(0),limit,crossing(pp)}
        for _,seg in pp:
            v=F(1)
            for _,c in seg:
                v-=c
                if v<limit: cuts.add(v)
        xx=sorted(x for x in cuts if 0<=x<=limit)
        yy=[float(sum(value(p,x) for p in pp)/len(pp)) for x in xx]
        return np.array(list(map(float,xx)))*100,yy
    fig,ax=plt.subplots(1,2,figsize=(width,2.36),layout=None,gridspec_kw={'width_ratios':[1.11,1]})
    fig.set_layout_engine(None)
    fig.subplots_adjust(left=.086,right=.966,top=.884,bottom=.212,wspace=.41)
    a,b=ax
    for p in ax:
        p.set_axisbelow(True)
        p.grid(axis='y',color='#d9e1e6',lw=.55)
    for kind,col in [('gain',blue),('signed',warm)]:
        x,y=coords(plans(kind),F(1,4))
        a.plot(x,y,color=col,lw=1.65)
    a.axhline(0,lw=.8,color=ink,zorder=1)
    a.text(10.8,9.2,'Positive part',color=blue,fontsize=7.5)
    a.text(1,2.17,'Signed',color=warm,fontsize=7.5)
    r=float(crossing(plans('signed')))*100
    a.scatter([r],[0],s=25,color=warm,edgecolors='white',lw=.8,zorder=4)
    a.annotate(f'{r:.2f}%',(r,0),(8,-3.3),color=warm,fontsize=7.5,
               arrowprops=dict(arrowstyle='-',color=warm,lw=.7))
    a.set(xlim=(0,25),ylim=(-4.3,12.5),xticks=[0,5,10,15,20,25],yticks=[-4,0,4,8,12],
          xlabel='Mass omitted per arm (%)',ylabel='Lower bound (days)')
    labs=['All','No 4','No 5','No 6']
    for y,(j,t) in enumerate(zip([0,4,5,6],labs)):
        v=100*float(crossing(plans('signed',j)))
        col=warm if j==0 else ink
        b.hlines(3-y,0,v,color=col,lw=1.35)
        b.scatter([v],[3-y],s=17,color=col)
        b.text(v+1.35,3-y,f'{v:.3f}%' if j==4 else f'{v:.2f}%',va='center',fontsize=7.4,color=col)
    b.set(xlim=(0,41),ylim=(-.43,3.43),xticks=[0,10,20,30,40],yticks=[0,1,2,3],xlabel='Signed threshold (%)')
    b.set_yticklabels(labs[::-1])
    for p,label in zip(ax,['(a)','(b)']):
        p.text(-.16,1.065,label,transform=p.transAxes,fontweight='bold')
    export(fig,'trimming')


def certificate_size():
    with (base/'results/sizes.csv').open() as f:
        rows=list(csv.DictReader(f))
    lengths=np.array([int(r['N']) for r in rows])
    score=np.array([float(F(r['mean'])) for r in rows])
    # All reported examples use rho zero and a 120-day cap.
    rel=score/120
    old=score+120/(lengths+1)
    step=np.sqrt(rel/lengths)
    improved=np.where(step<=1/(lengths+1),120*(2*step-step**2),old)
    assert improved[2]<32.32 and old[2]>37.58
    fig,ax=plt.subplots(1,2,figsize=(width,2.36),layout=None)
    fig.set_layout_engine(None)
    fig.subplots_adjust(left=.098,right=.963,top=.875,bottom=.217,wspace=.42)
    a,b=ax
    for p in ax:
        p.set_axisbelow(True)
        p.grid(axis='y',color='#d9e1e6',lw=.55)
    a.plot(lengths,score,'o-',color=teal,ms=2.4,lw=1.5)
    a.axhline(score[-1],color=ink,ls='--',lw=.9)
    a.annotate('Full value',(1,score[-1]),(1.7,11.88),color=ink,fontsize=7.6)
    a.scatter([11],[score[10]],c=teal,s=24,edgecolor='white',lw=.5,zorder=4)
    a.annotate(f'{100*score[10]/score[-1]:.2f}% at 11',(11,score[10]),(10.5,6.6),color=teal,fontsize=7.6,
               arrowprops=dict(arrowstyle='-',color=teal,lw=.7))
    a.set(xlim=(.3,22.6),ylim=(0,13.5),xticks=[1,5,11,16,22],yticks=[0,3,6,9,12],
          xlabel='Segments per trial',ylabel='Certified gain (days)')
    b.plot(lengths[:10],old[:10],':',color=ink,lw=1.45)
    b.plot(lengths[:10],improved[:10],'-o',color=blue,lw=1.45,ms=2.6)
    b.annotate('Additive only',(2,old[1]),(3.5,54),color=ink,fontsize=7.5,
               arrowprops=dict(arrowstyle='-',color=ink,lw=.7))
    b.annotate('Refined',(3,improved[2]),(1.8,12.3),color=blue,fontsize=7.5,
               arrowprops=dict(arrowstyle='-',color=blue,lw=.7))
    b.set(xlim=(.72,10.25),ylim=(0,69),xticks=[1,3,5,7,10],yticks=[0,15,30,45,60],
          xlabel='Segments per trial',ylabel='Upper bound on full gain (days)')
    for p,label in zip(ax,['(a)','(b)']):
        p.text(-.19,1.08,label,transform=p.transAxes,fontweight='bold')
    export(fig,'size')


def profile():
    from plateau import cutoff
    fig,ax=plt.subplots(1,2,figsize=(width,2.48),layout=None)
    fig.set_layout_engine(None)
    fig.subplots_adjust(left=.096,right=.97,top=.89,bottom=.22,wspace=.41)
    a,b=ax
    n=np.arange(2,11)
    lower=(2*n+1)/(n+1)**2
    upper=np.array([float(cutoff(int(j))[1]) for j in n])
    assert abs(upper[0]-(3+2*np.sqrt(np.e))/9)<1e-13
    s,t=lower[0],upper[0]
    for p in ax:
        p.set_axisbelow(True)
        p.grid(axis='y',color='#e2e8eb',lw=.5)
    v=np.linspace(0,s,200)
    a.plot(v,2*(1-np.sqrt(1-v))**2,color=blue,lw=1.7,zorder=3)
    a.plot([s,t],[s-1/3,t-1/3],color=teal,lw=2.3,zorder=4)
    a.plot([t,1],[t-1/3,1-1/3],color=ink,lw=.84,ls=(0,(2,2)))
    a.plot([t,1],[t-1/3,1],color=ink,lw=.84,ls=(0,(2,2)))
    a.fill([t,1,1],[t-1/3,1-1/3,1],color='#f3ddc8',zorder=1.7)
    a.scatter([s,t],[s-1/3,t-1/3],s=17,color=teal,lw=.5,edgecolor='white',zorder=5)
    a.scatter([1],[1],s=12,color=ink,zorder=5)
    a.annotate('Bounds',(.902,.695),(.39,.83),fontsize=7.5,color=warm,
               arrowprops=dict(arrowstyle='-',color=warm,lw=.7))
    a.annotate('Linear',(.627,.296),(.15,.53),fontsize=7.5,color=teal,
               arrowprops=dict(arrowstyle='-',color=teal,lw=.7))
    a.annotate(r'$2x^2$',(.38,.09),(.12,.27),fontsize=8,color=blue,
               arrowprops=dict(arrowstyle='-',color=blue,lw=.7))
    a.set(xlim=(-.006,1.026),ylim=(-.023,1.04),xticks=[0,.25,.5,.75,1],yticks=[0,.25,.5,.75,1],
          xlabel=r'Full value $v$',ylabel=r'Minimum short value $f_2(v)$')
    b.axvline(.5,color=ink,lw=.9,ls=(0,(2,2)))
    b.hlines(n,lower,upper,color=teal,lw=1.65)
    b.scatter(lower,n,color=blue,s=15,zorder=3,lw=.5,edgecolor='white')
    b.scatter(upper,n,color=teal,s=15,zorder=3,lw=.5,edgecolor='white')
    b.set(xlim=(.10,.76),ylim=(10.56,1.28),xticks=[.2,.3,.4,.5,.6,.7],yticks=n,
          xlabel=r'Full value $v$',ylabel=r'Segments $N$')
    for p,lab in zip(ax,['(a)','(b)']):
        p.text(-.19,1.06,lab,transform=p.transAxes,fontweight='bold')
    export(fig,'profile')


if __name__=='__main__':
    compression()
    sensitivity()
    certificate_size()
    profile()
