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

from scipy.optimize import brentq
from scipy.special import zeta
from matplotlib.patches import Rectangle
C=pi*pi/30
cs=1/(2*pi*pi)
def taper(n):
    th=pi/(n+1)
    w=(n+1)/2*np.tan(th/2)**2
    j=np.arange(1.,n)
    def ac(p):
        return ((n+1-j)*np.cos(j*p*th)+np.sin(j*p*th)/np.tan(p*th))/(n+1)
    return 6*cs*np.sum((w*ac(1)+(1-w)*ac(2))/j**4)
def direct(n):
    th=pi/(n+1)
    idx=np.arange(1.,n+1)
    v=sqrt(2/(n+1))*np.sin(th*idx)
    u=sqrt(2/(n+1))*np.sin(2*th*idx)
    w=1/v.sum()**2
    return 6*cs*sum((w*v[:-i]@v[i:]+(1-w)*u[:-i]@u[i:])/i**4 for i in range(1,n))
for n in (2,3,4,5,10,20,50,100,500,1000,10000):
    if n<=100: assert abs(direct(n)-taper(n))<1.e-12
    assert C-pi*pi/(n+1)**2<=taper(n)<=C
    print('N, taper, scaled loss',n,taper(n),(n+1)**2*(C-taper(n)))
def horizon(G,lam,B):
    s=G/(360*pi); K=8*pi*G*B/3
    def f(z):
        u=lam+K*z**4
        return sqrt((1+sqrt(1-4*s*u))/(2*u))
    return quad(f,0,1,epsabs=1e-13,epsrel=1e-13)[0]
def sandwich(B,G=0.001,lam=1):
    T=horizon(G,lam,B)
    r=(C/B)**.25
    assert r<2*T
    N=1+int(2*T/r)
    lo=r*(max(sqrt(3)/pi**2,taper(N))/C)**.25
    return T,r,N,2*T+lo,2*T+r
for y in [1,10,100,1000]:
    print('B, T, r, N, lower and upper period',y,*sandwich(y))
def phi(q):return sqrt((1+sqrt(1-q))/2)
def F(q):
    def f(z):
        u=q*z**4
        return q*z*z/(2*(1+sqrt(1-u))*(1+phi(u)))
    return q**(-.25)*(1+quad(f,0,1,epsabs=1e-13)[0])
P0=pi/2**.25
cross=brentq(lambda q:F(q)-P0,.001,.95,xtol=1e-14)
print('transition',cross)
assert abs(cross-.0206027542437)<1e-11
A=quad(lambda x:1/sqrt(1+x**4),0,np.inf)[0]
for d in [1e-6,1e-9,1e-12]:
    q=cross
    f=lambda z:phi(d+q*z**4)/sqrt(d+q*z**4)
    # Integrate only the small difference and the tail change.
    def j(u):return sqrt(u)/(2*(1+sqrt(1-u))*(1+phi(u)))
    part=quad(lambda z:j(d+q*z**4)-j(q*z**4),0,1,epsabs=1e-16)[0]
    tail=quad(lambda x:d*x**4/(sqrt(q)*sqrt(q+d*x**4)*(sqrt(q)+sqrt(q+d*x**4))),0,1)[0]
    print('reference residual of upper design / d^.75',d,(tail-part)/d**.75)
# Mellin integral. For t<pi use the modular transformation of the theta function.
def theta(t):
    m=np.arange(0.,18)
    if t<pi:return 2*sqrt(pi/t)*np.sum(exp(-pi*pi*(m+.5)**2/t))
    return 1+2*np.sum((-1.)**m[1:]*exp(-m[1:]**2*t))
cube=cs*quad(lambda t:t*(1-theta(t)**3),0,45,epsabs=1e-11)[0]
ax=cs*quad(lambda t:8/pi**2*np.arctan(exp(-t/2))**2*t**3/6,0,np.inf)[0]
print('axial, cube obstruction, radial',ax,cube,C)
assert abs(cube-.19571016477)<1e-9 and abs(ax-.03956154654)<1e-9
# Cauchy support geometry in the two-dimensional central section.
f,a,b=axes()
for p,cubic in [(a,False),(b,True)]:
    p.set_aspect('equal');p.set_xlim(-1.53,1.53);p.set_ylim(-1.34,1.34)
    for x,y in [(3.,0),(-3.,0),(0,3.),(0,-3.)]:
        p.add_patch(Circle((x,y),2,facecolor='#f7e1d7',ec=clay,lw=1.3))
    p.add_patch(Circle((0,0),1,facecolor='#d3eae6',edgecolor=sea,ls='--' if cubic else '-',lw=1.4))
    if cubic:
        p.add_patch(Rectangle((-1,-1),2,2,facecolor=sea,alpha=.15))
        p.add_patch(Rectangle((-1,-1),2,2,ec=sea,fill=False,lw=1.4))
        p.scatter([.88],[.88],c=clay,s=18,zorder=4)
    p.plot([0,1],[0,0],color=ink,lw=1)
    p.text(.5,.08,r'$\delta$',ha='center',fontsize=12)
    p.scatter([0],[0],s=18,c=ink)
    p.set_xticks([-1,0,1]);p.set_yticks([-1,0,1])
    for sp in p.spines.values():sp.set_visible(False)
    title(p,'Radial support' if not cubic else 'Cubic support')
save(f,'front')
f,a,b=axes()
bs=np.geomspace(1,1000,280);v=np.array([sandwich(x) for x in bs])
a.semilogx(bs,2*v[:,0],c=ink,label='Twice the horizon')
a.fill_between(bs,v[:,3],v[:,4],color=sea,alpha=.24)
a.semilogx(bs,v[:,3],c=sea,lw=1.3,label='Necessary bound')
a.semilogx(bs,v[:,4],c=clay,lw=1.3,label='Sufficient above')
a.set(xlabel=r'Budget $B$',ylabel='Initial period')
a.legend(frameon=False,fontsize=8)
title(a,'The moving length threshold')
q=np.geomspace(.004,.25,210)
b.semilogx(q,[P0-F(x) for x in q],color=sea,lw=2)
b.axhline(0,color=ink,lw=.75);b.axvline(cross,color=clay,ls='--')
b.annotate('0.020603',(cross,0),xytext=(5,-32),textcoords='offset points',color=clay)
b.set(xlabel='Scaled budget q',ylabel=r'$P_0-F(q)$')
title(b,'Leading correction to the reference')
save(f,'budget')
f,a,b=axes()
def g(x):
    if x>=1:return -x**-4
    return zeta(3,1+x)+(1-x)*zeta(4,1+x)-zeta(3,2-x)+(1-x)*zeta(4,2-x)
g0=2*zeta(4,1)
assert abs(g(0)-g0)<1.e-13
x=np.linspace(-2.,2.,1001)
a.plot(x,[g(abs(y)) for y in x],color=sea,lw=2)
for y in (-1,0,1):a.axvline(y,ls=':',color=clay,lw=.8)
a.axhline(0,color=ink,lw=.5)
a.set(xlabel=r'Offset $x$',ylabel=r'$g(x)$')
title(a,'The limiting energy transform')
x=np.geomspace(.00001,1,251)
b.semilogx(x,[(g0-g(y))/y for y in x],color=clay,lw=2)
b.axhline(4*g0,color=ink,lw=.7,ls='--')
b.set(xlabel='Positive offset',ylabel='Secant slope')
title(b,'A finite slope at the cusp')
save(f,'rigid')

