"""Rebuild the paper's vector figures and print independent checks."""
import numpy as np
from numpy import pi,exp,sqrt
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.integrate import quad
from scipy.special import expit,ndtr,roots_hermitenorm
from scipy.optimize import minimize_scalar
ink,sea,clay,lilac='#152D42','#006B69','#B44B2F','#63438D'
mpl.rcParams.update({'font.size':10,'axes.labelsize':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b0bcc3','text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42})
def save(fig,name):
    fig.savefig(name+'.pdf',bbox_inches='tight',pad_inches=.07,metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)
def title(ax,s):
    ax.set_title(s,loc='left',pad=11,fontsize=11,weight='bold')
def axes():
    fig,(a,b)=plt.subplots(1,2,figsize=(8.1,3.02),gridspec_kw={'wspace':.36})
    return fig,a,b
from itertools import product,combinations
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from wick import check_noise
check_noise()

def theta(t):
    if t<pi:
        return 2*sqrt(pi/t)*sum(exp(-pi*pi*(j+.5)**2/t) for j in range(15))
    return 1+2*sum((-1)**j*exp(-t*j*j) for j in range(1,15))
def B(M):
    s=np.arange(0,M,dtype=float)
    w=(1-s/M)*(-1.)**s*np.where(s>0,2.,1.)
    d=s[:,None]**2+s[None,:]**2
    v=w[:,None]*w[None,:]
    total=0.
    for u,h in zip(s,w):
        z=d+u*u
        if u==0:z[0,0]=1.
        total+=h*(v/z**2).sum()
    return (1-total)/(2*pi*pi)
inf=sum(quad(lambda t:t*(1-theta(t)**3),a,b,epsabs=1.e-12,epsrel=1.e-12)[0] for a,b in [(0,pi),(pi,48)])/(2*pi*pi)
assert abs(inf-.1957101647)<1e-9
print('Lattice lower limit %.12f, radial upper comparison %.12f'%(inf,pi*pi/30))
M=[2,3,4,6,8,12,16,24,32,48,64,96]
vals=[B(m) for m in M]
for m,z in zip(M,vals):
    if m<9:
        direct=-sum((-1)**sum(i)*np.prod(1-np.abs(i)/m)/sum(j*j for j in i)**2 for i in product(range(1-m,m),repeat=3) if any(i))/(2*pi*pi)
        assert abs(direct-z)<1e-13
    print('M =%3d   lower test %.10f'%(m,z))

# Numerical checks of dilation derivative and determinant identities.
rng=np.random.default_rng(20261228)
k=np.geomspace(.05,100,400)
def pair(k):
    Q=1/(2*sqrt(k*k+1))
    return Q,1/(4*Q)+np.exp(-k)
Q,P=pair(k)
n=(P+k*k*Q-k)/2;v=(P-k*k*Q)/2
np.testing.assert_allclose(k*k*(Q*P-.25),n*(n+k)-v*v,atol=2e-12)
f=(sqrt(k*k+4*v*v)-k)*.5
np.testing.assert_allclose((f-n)*(k+f+n)/(k*k*Q),1/(4*Q)-P,atol=2e-12)
def energy(t):
    q,p=pair(k*(1+t))
    return (p/(1+t)+(1+t)*q*k*k-k)/2
def base(x):
    q,p=pair(x)
    return (p+x*x*q-x)/2
h=1.e-5
np.testing.assert_allclose((energy(h)-energy(-h))/(2*h),(base(k*(1+h))-base(k*(1-h)))/(2*h)-n,atol=5e-8)
print("Algebraic test only, without a spatial support claim. Dilation and uncertainty identities passed.")

fig=plt.figure(figsize=(8.3,2.9))
a=fig.add_axes([.03,.01,.39,.98],projection='3d')
verts=list(product([-1,1],repeat=3))
for u,v in combinations(verts,2):
    if sum(x!=y for x,y in zip(u,v))==1:a.plot(*zip(u,v),color=ink,lw=.85)
for j in range(3):
    def pt(x,y):
        p=[x,y];p.insert(j,1 if j!=1 else -1);return p
    a.add_collection3d(Poly3DCollection([[pt(x,y) for x,y in [(-1,-1),(1,-1),(1,1),(-1,1)]]],facecolor=sea,alpha=.09))
u,w=np.mgrid[0:2*pi:80j,0:pi:45j]
a.plot_surface(np.cos(u)*np.sin(w),np.sin(u)*np.sin(w),np.cos(w),color=sea,alpha=.38,linewidth=0)
a.scatter([.84],[-.84],[.84],s=42,c=clay);a.set_axis_off();a.set_box_aspect([1,1,1]);a.view_init(23,-54)
b=fig.add_axes([.55,.20,.43,.65])
x=np.arange(1,9)
b.bar(x,np.log(2)*np.ones(8),color=[sea,ink]*4,width=.87)
b.set(xticks=x,xlabel='Frequency doubling',ylim=(0,1),yticks=[0,np.log(2)],yticklabels=['0','log 2'])
title(b,'First moment per octave')
save(fig,'front')
fig,a,b=axes()
a.semilogx(M,vals,'o-',color=sea);a.axhline(inf,color=clay,ls='--')
a.set(xticks=[2,4,8,16,32,64],xticklabels=[2,4,8,16,32,64],xlabel='Sites along one edge',ylabel='Energy bound')
a.text(2,.185,'Infinite test',color=clay);title(a,'Finite alternating sums')
x=np.array([0,1])
b.bar(x-.16,inf/np.array([1,16]),width=.30,color=sea,label='Lattice bound')
b.bar(x+.16,(pi**2/30)/np.array([1,16]),width=.30,color=ink,label='Radial infimum')
b.set(xticks=x,xticklabels=['1','2'],xlabel='Support half-width');b.legend(frameon=False,fontsize=9)
title(b,'Two support sizes')
save(fig,'lattice')
fig,a,b=axes()
for j in range(7):
    t=np.linspace(2**j,2**(j+1),99)
    a.fill_between(t,1/t,0,color=sea if j%2==0 else ink,alpha=.86)
    b.plot(t,np.log(t),color=sea if j%2==0 else ink,lw=4)
    val=quad(lambda x:x*x**-2,t[0],t[-1])[0]
    assert abs(val-np.log(2))<1e-12
for ax in (a,b):ax.set(xscale='log',xticks=2**np.arange(8),xticklabels=2**np.arange(8),xlabel='Cutoff R')
title(a,'Mass beyond the cutoff, 1/R');title(b,'First moment below it, log R')
save(fig,'shells')
print("Comparison measure checked over seven doubling ranges.")
