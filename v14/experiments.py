"""Reproduce all quantitative illustrations and test finite instances of the arguments."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import math as m, numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from itertools import product
mpl.rcParams.update({'font.size':10,'axes.spines.right':False, 'axes.spines.top':False, 'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.labelcolor':'#294050','text.color':'#152d42','axes.edgecolor':'#a7b9c1','xtick.color':'#455f71','ytick.color':'#455f71'})
def save(f,name):
    f.savefig(name+'.pdf',metadata={'CreationDate':None,'ModDate':None},bbox_inches='tight',pad_inches=.08)
    plt.close(f)
teal,red,navy='#00675e','#b9472b','#274f88'

import dustcheck as dc, chargecheck

def cell(site,w):
    # Each residue encodes one of the bits, cycling through axes.
    dim=len(site)
    q,r=zip(*(divmod(x,w) for x in site))
    j,i=divmod(sum(u*w**v for v,u in enumerate(r)),dim)
    return (q[i]>>j)&1

def window_checks():
    for d in (2,3):
        w=2
        sites=list(product(range(w),repeat=d))
        qvals=list(product(*(range(2**len(sites[i::d])) for i in range(d))))
        for s in sites:
            found=set()
            for q in qvals:
                word=tuple(cell(tuple(w*a+b+c for a,b,c in zip(q,s,r)),w) for r in sites)
                found.add(word)
            assert len(found)==2**(w**d)
        print('Dimension',d,'| all',len(found),'words once per offset,',len(sites),'offsets')
    # Independent test of decoding the carries at much larger volumes.
    rng=np.random.default_rng(280026)
    trials=0
    for w in (3,4,5):
        for _ in range(75):
            q=np.array([rng.integers(2**len(range(i,w**3,3))) for i in range(3)])
            s=rng.integers(0,w,3)
            decoded=[0]*3
            for idx in range(w**3):
                j,i=divmod(idx,3)
                r=np.array([idx//w**a%w for a in range(3)])
                word=cell(w*q+s+((r-s)%w),w)
                carry=(r[i]<s[i]) and decoded[i]==(1<<j)-1
                decoded[i]+=int(word^int(carry))<<j
            assert np.all(q==decoded)
            trials+=1
    print(trials,'additional inversions, window sides 3 to 5')

def constraints():
    rng=np.random.default_rng(132)
    for _ in range(500):
        H,a=rng.uniform(.1,3,2);k=rng.normal(size=3)
        n=np.linalg.norm(k);e=k/n
        rho=rng.normal();j=rng.normal(size=3)+1j*rng.normal(size=3)
        beta=j@e;w=j-e*beta
        Z=8*m.pi/(1j*n)*(np.outer(e,w)+np.outer(w,e)+beta*(3*np.outer(e,e)-np.eye(3))/2)
        q=8*m.pi*a*a*rho/n**2*np.eye(3)
        assert np.max(np.abs(1j*k@Z-8*m.pi*j))<2e-12
        assert abs((n*n*np.trace(q)-k@q@k)/a**2+2*H*np.trace(Z)-16*m.pi*rho)<2e-12
        Z0=8*m.pi*rho/(3*H)*np.eye(3)
        assert abs(2*H*np.trace(Z0)-16*m.pi*rho)<1e-12
    print('500 Fourier constraint tests, including the homogeneous density equation')

def contrast(u,age,sg):
    s,rs=dc.profile(u,1,.005*sg)
    x=dc.scale(age,s)
    a=2**(1/3)*np.sinh(1.5*age)**(2/3)
    q=np.sqrt(2/x+x*x+s)*dc.moment(x,s)/(2*x)
    return 100*((a/x)**3/(1+rs*q)-1)
def figures():
    fig,axes=plt.subplots(1,2,figsize=(8.2,2.10))
    fig.subplots_adjust(wspace=.36)
    for j,ax in enumerate(axes):
        for sg,col in [(1,teal),(-1,red)]:
            x=np.linspace(0,.62,226) if j==0 else np.linspace(.005,3,132)
            v=[contrast(t,1,sg) if j==0 else contrast(0,t,sg) for t in x]
            ax.plot(x,v,color=col,linewidth=2)
        ax.axhline(0,color='#96aab4',lw=.7)
        ax.set_ylim((-2.65,2.85) if j==0 else (-3.15,3.25));ax.set(xlabel='Radius  r / b' if j==0 else 'Age  Ht',ylabel='Density contrast (%)')
        ax.text(.97,.72 if j else .94,'positive sign',ha='right',transform=ax.transAxes,color=teal,fontsize=9)
        ax.text(.97,.23 if j else .018,'negative sign',ha='right',transform=ax.transAxes,color=red,fontsize=9)
    save(fig,'front')
    fig,axs=plt.subplots(1,2,figsize=(7.4,2.86))
    fig.subplots_adjust(wspace=.28)
    for ax,starts,title in zip(axs,[(0,0),(3,1)],['Aligned block','Translated window']):
        for i,j in product(range(8),repeat=2):
            color=teal if cell((i,j),2) else '#d4e4e6'
            ax.add_patch(Rectangle((i,j),1,1,facecolor=color,edgecolor='white',lw=.9))
        for r in range(0,9,2):
            ax.axhline(r,color='#7694a1',lw=.6)
            ax.axvline(r,color='#7694a1',lw=.6)
        ax.add_patch(Rectangle(starts,2,2,ec='#eb723c',lw=3,fill=False,zorder=4))
        ax.set(xlim=(-.05,8.05),ylim=(-.05,8.05),aspect='equal')
        ax.axis('off');ax.set_title(title,color='#152d42',fontsize=11,pad=6)
    save(fig,'windows')
if __name__=='__main__':
    chargecheck.check_charge();dc.main();constraints();window_checks();figures()

