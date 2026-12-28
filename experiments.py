import os,json
os.environ.setdefault("SOURCE_DATE_EPOCH","1798416000")
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
ink,sea,clay,mist='#152d42','#006b69','#a44225','#d9e0e4'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.2,'text.color':ink,'axes.edgecolor':mist,
 'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,'xtick.color':ink,'ytick.color':ink,
 'axes.titlesize':10,'axes.titleweight':'bold','legend.fontsize':8.25,'legend.frameon':False,'axes.titlepad':9,
 'lines.linewidth':2.1,'axes.grid':True,'grid.color':'#e0e6e9','grid.linewidth':.55,'axes.axisbelow':True})
def save(f,name):
    f.tight_layout(pad=.6,w_pad=1.8)
    f.savefig(name+'.pdf',bbox_inches='tight',pad_inches=.04)
    plt.close(f)
def title(a,t):a.set_title(t,loc='left',color=ink)
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from math import pi,sqrt
from grid import grid
from matplotlib.patches import Circle
from mpl_toolkits.mplot3d import Axes3D
rng=np.random.default_rng(140972)
# Distances in units of T, c=1.
ell,beta=1.25,.8
f,(a,b)=plt.subplots(1,2,figsize=(7.55,2.54),sharey=True)
for ax,v,name in [(a,0,'01   At rest'),(b,beta,'02   Moving to meet the signal')]:
    t=np.linspace(0,1,160)
    ax.plot(t,t,c=clay,label='Outbound light')
    ax.plot(ell-v*t,t,c=sea,label='Image of receiver')
    ax.axhline(1,c=ink,ls=':',lw=1.1);ax.set(xlim=(-.04,1.42),ylim=(-.035,1.12),xlabel='Comoving position')
    if v:
        star=ell/(1+v);ax.scatter(star,star,c=ink,zorder=4)
        ax.annotate('Meeting at 25/36',(star,star),(.05,.4),arrowprops=dict(arrowstyle='->',color=ink),fontsize=8)
    else:ax.legend(loc='lower center',bbox_to_anchor=(.53,.03),fontsize=7.7)
    title(ax,name)
a.set_ylabel('Conformal time')
save(f,'mission')
def prob(L,t,x):
    return max(0.,1-(L*L+x*x-t*t)/(2*L*x)) if x else 0.
def cap(L,t,v):
    if L<t: return 1.
    if v==0: return 0.
    if L==t: return 1.
    return prob(L,t,min(v*t,sqrt(L*L-t*t)))
errors=[]
for _ in range(1000):
    t=rng.uniform(.001,1);L=rng.uniform(1,2);v=rng.uniform(.01,.999)
    x=minimize_scalar(lambda a:(L**2+a*a-t*t)/(2*L*a),bounds=(0,v*t),method='bounded',options={'xatol':1e-12}).x
    errors.append(abs(prob(L,t,x)-cap(L,t,v)))
print('Maximum error vs independent optimisation, 1000 cases',max(errors));assert max(errors)<2e-7
p=cap(ell,1,beta);R=(1-p)/(2-p)
print('Limiting coverage, risk, meeting',p,R,ell/(1+beta))
assert abs(R-3/8)<1e-13 and abs(ell/(1+beta)-25/36)<1e-14
P=4/3
D=quad(lambda s:P*(1-s)/sqrt(1+P**2*(1-s)**2),0,1)[0]
assert abs(D-.5)<1e-14
print('Free fall allowance and initial speed',D,P/sqrt(1+P**2))
for matter in (.3,2/3,.84):
    T=quad(lambda z:1/sqrt(1-matter+matter*z**3),0,1,epsabs=1e-13)[0]
    print('Matter, q0, H0*T, upper bound',matter,1.5*matter-1,T,1/sqrt(1-matter))
f=plt.figure(figsize=(7.55,2.83));a=f.add_subplot(121,projection='3d');b=f.add_subplot(122)
for l,u,col in [(-1,-.6,sea),(-.6,.6,'#d7e2e6'),(.6,1,sea)]:
    z,phi=np.meshgrid(np.linspace(l,u,27),np.linspace(0,2*pi,100))
    a.plot_surface(np.cos(phi)*np.sqrt(1-z*z),np.sin(phi)*np.sqrt(1-z*z),z,
                   color=col,rstride=1,cstride=1,linewidth=0,antialiased=False,shade=True)
a.set_box_aspect([1,1,1],zoom=1.3);a.set_axis_off();a.view_init(17,30)
a.set_title('01   Directions giving a return',pad=3)
for v,c in [(.25,clay),(.5,ink),(.8,sea)]:
    Ls=np.linspace(1,2,241);ps=np.array([cap(l,1,v) for l in Ls]);b.plot(Ls,(1-ps)/(2-ps),label=f'β = {v:g}',c=c)
b.scatter(ell,R,color=clay,zorder=6);b.set(xlabel='Period length / T',ylabel='Risk infimum',xlim=(1,2),ylim=(0,.53))
b.legend(loc='lower right');title(b,'02   Cost of an unknown direction')
save(f,'directions')
rows=[]
for n in (2,4,8,16,32,64):
    a0,a1=grid(n,False),grid(n,True);rows.append((n,*a0,*a1))
print('n, then mean, variance, variance/h under the cover and the quotient')
for row in rows:print(*[f'{x:.9g}' for x in row])
n,mu,v,r,mu1,v1,r1=np.array(rows).T
f,(a,b)=plt.subplots(1,2,figsize=(7.6,2.49))
u=np.linspace(.4,.91,300);K=lambda d:pi/12*(1+d)*np.maximum(.5-d,0)**2
a.plot(u,K(u)+K(1.25-u),color=sea,label='Periodic')
a.plot(u,K(u),ls='--',color=clay,label='Cover')
a.axvline(.75,ls=':',lw=1.25,c=ink);a.set(xlabel='Axial separation',ylabel='Covariance');a.legend(loc='upper center')
title(a,'01   A contribution appears')
b.plot(n,v1,'o-',color=sea,label='Periodic');b.plot(n,v,'x--',color=clay,label='Cover')
b.set(xlabel='Grid width in points',ylabel='Variance',xscale='log',yscale='log')
b.set_xticks(n,labels=[str(int(i)) for i in n]);b.minorticks_off();b.legend()
title(b,'02   Variance of the shifted statistic')
save(f,'variance')

