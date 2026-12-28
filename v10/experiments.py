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


def bound(N):
    j=np.arange(1.,N)
    return 3/pi**2*np.sum((1-j/N)*(1/N+(1-1/N)*np.cos(2*pi*j/N))/j**4)
def shell():
    f,a,b=axes()
    for x,c in [(0,sea),(1.48,clay)]:
        a.add_patch(Circle((x,0),1,fc=c+'22',ec=c,lw=1.6))
        a.plot([x,.71],[0,.49],color=c,marker='o',ms=4)
    a.plot([0,1.48],[0,0],ls=':',color=ink)
    for x,y,t in [(0,-.18,'0'),(1.48,-.18,r'$\ell$'),(.71,.62,r'$x$'),(.24,.32,r'$r$'),(1.18,.32,r'$s$')]:
        a.text(x,y,t,ha='center')
    a.set_aspect('equal');a.axis('off');title(a,'01   Two lifts, one covariance')
    ns=np.arange(3,141)
    b.plot(ns,[bound(n) for n in ns],'.',color=sea,ms=4)
    b.axhline(pi**2/30,ls='--',color=clay);b.text(15,.334,r'$\pi^2/30$',color=clay)
    b.set(xscale='log',xlabel='Number of sites N',ylabel='Dimensionless bound',ylim=(-.03,.37))
    title(b,'02   The finite shell test')
    save(f,'shell')
    for n in [3,4,5,10,20,50,100,1000,10000]:print('sites',n,'lower',round(bound(n),10))
    assert abs(bound(10000)-pi**2/30)<.0001
shell()


f,a,b=axes()
for ax,L in [(a,2.65),(b,2.20)]:
    R=.45
    for x,sign in [(0,1),(L,-1)]:
        ax.fill_between([x,x+sign],0,[1,0],color=sea,alpha=.18)
        ax.plot([x,x+sign],[1,0],lw=1.7,color=sea)
        ax.plot([x,x],[0,1],':',color=ink)
        ax.plot(x,1,'o',color=sea,ms=5)
    ax.plot([1,1+R],[.025,.025],c=clay,lw=5,solid_capstyle='butt')
    ax.text(1.23,.12,'R',color=clay,ha='center')
    ax.annotate('',xy=(L,.72),xytext=(0,.72),arrowprops=dict(arrowstyle='<->',color=ink))
    ax.text(L/2,.80,f'L = {L:.2f}',ha='center')
    ax.set(xlim=(-.07,2.76),ylim=(-.03,1.08),yticks=[0,.5,1],xlabel='Comoving distance')
    ax.set_ylabel('Conformal time' if ax==a else '')
title(a,'01   Beyond the correlation range')
title(b,'02   A detectable image')
save(f,'front')
def weights(t):
    return 4*exp(-2*pi*t)/(-np.expm1(-2*pi*t))**2
def A(x):
    return 2*pi*quad(lambda t:t**4*weights(t)/(x*x+t*t),0,16,epsabs=1e-13)[0]
for j,ref in [(2,1/3),(4,1/15),(6,1/21)]:
    val=2*pi*quad(lambda t:t**j*weights(t),0,18)[0]
    assert abs(val-ref)<1e-10
    print('moment',j,val)
x=np.r_[np.geomspace(.0002,.49,64),.5,np.geomspace(.51,55,80)]
y=np.array([A(z) for z in x]); h=np.sinc(x)**2
assert (2*x*y>=h*(1/9-y*y)-1e-10).all()
rho=quad(lambda t:t**3*4/np.expm1(2*pi*t),0,18,epsabs=1e-14)[0]/(8*pi**2)
print('energy',rho,'scaled',rho*(2*pi)**4)
assert abs(rho*(2*pi)**4-pi**2/30)<1e-10


def horizon(e):
    # G = 0.01, lambda=1
    def inv(z):
        y=1+8*pi*.01*e*z**4/3
        return sqrt((1+sqrt(1-4*.01*y/(360*pi)))/(2*y))
    return quad(inv,0,1)[0]
f,a,b=axes()
energies=np.geomspace(.005,100,170)
travel=np.array([2*horizon(e) for e in energies])
a.semilogx(energies,travel,color=sea,label='Twice the horizon')
a.plot(energies,travel+(pi**2/(30*energies))**.25,color=clay,label='Design boundary')
a.set(xlabel='Excess density',ylabel='Length',ylim=(0,5.2));a.legend(frameon=False,fontsize=9)
title(a,'01   The mean gravitational source')
xs=np.linspace(.03,1,110);n=np.arange(1,2000,2)[:,None];d=(xs**2+n**2)
M={j:np.sum(d**(-j),axis=0)/(2*pi*pi) for j in range(1,6)}
br=36*M[3]**2-48*M[2]*M[4]+24*M[1]*M[5]
assert (br>=12*M[3]**2).all()
b.plot(xs,14*(2*xs)**4/9*br,c=sea);b.set(xlabel='Transverse separation',ylabel='Connected stress difference')
title(b,'02   The fluctuating source')
save(f,'gravity')
print('Horizon and required length')
for e in [.01,.1,1,10,100]:print(e,horizon(e),2*horizon(e)+(pi**2/(30*e))**.25)
# Dust in units H(0)=1
def D(b):
    return quad(lambda z:1/(sqrt(.7+.3*z**3)*(1+b*2*(1-sqrt(.7+.3*z**3))/.9)),0,1)[0]
for b in [0,.01,.03,.12]:print('b, D',b,D(b))
assert D(.12)<D(.03)<D(0)

