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

from scipy.integrate import quad
from scipy.special import erfc,gammaincc
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle
def bump(s):
 y=np.minimum(.999999,s)
 return np.where(s<1,np.exp(-y/(1-y)),0.)
def lap(s):
 y=np.minimum(.999999,s)
 return 2*(y*y+4*y-3)*bump(s)/(1-y)**4
def contrast(s,sig,eps=.001):
 return -sig*eps*lap(s)/(2*m.pi*(1+sig*eps*bump(s))**5)
def style(a):
 a.grid(axis='y',lw=.45,alpha=.4);a.set_axisbelow(True)
x=np.linspace(-1.05,1.05,441);xx,yy=np.meshgrid(x,x);s=xx**2+yy**2
cmap=LinearSegmentedColormap.from_list('contrast',[red,'#f8fafb',teal])
fig,(a,b)=plt.subplots(1,2,figsize=(6.6,2.32),gridspec_kw={'width_ratios':[1,1.45]},layout='constrained')
v=contrast(s,1)*1000;vm=abs(v).max()
a.imshow(v,extent=[-1.05,1.05,-1.05,1.05],origin='lower',cmap=cmap,vmin=-vm,vmax=vm)
a.add_patch(Circle((0,0),1,fc='none',ec=navy,lw=.6));a.set_title('A section through one mark',fontsize=10);a.axis('off')
for sig,col in [(1,teal),(-1,red)]:b.plot(x,1000*contrast(x*x,sig),color=col,lw=1.4,label='Positive mark' if sig==1 else 'Negative mark')
b.set_title('Density contrast in thousandths',fontsize=10);b.set_xlabel('Signed distance from the centre');b.legend(frameon=False,ncol=2,fontsize=8,loc='upper center');b.set_ylim(-2.5,3.4);style(b);save(fig,'front')
fig,a=plt.subplots(figsize=(6.7,2.17),layout='constrained')
a.fill_between([-3.5,3.5],0,1,color='#f3f6fa')
a.fill([-3,3,2,-2],[0,0,1,1],color='#c8e3dd')
a.fill_between([-2,2],0,1,color='#76b5a8')
for i in [-1,1]:a.plot([3*i,2*i],[0,1],color=teal);a.plot([2*i,2*i],[0,1],ls='--',lw=.85,color=navy)
for i in np.arange(-3.25,3.4,.5):a.plot([i-.08,i+.08],[0,0],'o',ms=3,color=red)
a.scatter([0],[.35],s=27,color=navy);a.text(.12,.33,'Anchor',color=navy);a.text(0,.74,'Common observation cylinder',ha='center',color=navy,weight='bold')
a.set_xlim(-3.5,3.5);a.set_xticks(range(-3,4));a.set_ylim(-.07,1.04);a.set_yticks([0,1],['Initial','Limit']);a.set_xlabel('Offset in units of the travel bound D');a.set_ylabel('d(t) / D');save(fig,'cone')
fig,(a,b)=plt.subplots(1,2,figsize=(6.65,2.53),layout='constrained')
rng=np.random.default_rng(20261228)
for j in range(5):
 for i in range(5):
  sg=rng.choice([-1,1])
  for q in [-1,1]:
   a.add_patch(Circle((i+sg*q/6,j),.116,color=teal if q>0 else red))
a.set_aspect('equal');a.set_xlim(-.5,4.5);a.set_ylim(-.5,4.5);a.set_xticks([]);a.set_yticks([]);a.axis('off');a.set_title('The order carries a bit',fontsize=10)
g=np.linspace(.2,10,401)
b.semilogy(g,gammaincc(1.5,g*g/8),color=teal,label='Three-dimensional tail')
b.semilogy(g,2**1.5*np.exp(-g*g/16),color=red,ls='--',label='Exponential bound')
b.set_xlabel('Margin divided by smoothing scale');b.set_title('Leakage through the margin',fontsize=10);b.legend(fontsize=8,frameon=False);style(b);save(fig,'heat')
print('Initial illustration only: radius 1, density 1, epsilon .001')
for sig in [1,-1]:
 u=contrast(x*x,sig)
 assert np.all(u> -1)
 vol,flux,en=[quad(lambda y:4*m.pi*y*y*(1+sig*.001*bump(y*y))**6*(1+contrast(y*y,sig))**p,0,1,epsabs=1.e-11)[0] for p in [0,.8,1]]
 print('sign, centre density, ball volume, particle flux (w=1/4), energy',sig,*['%.10f'%z for z in [1+contrast(0.,sig),vol,flux,en]])
 for e in [.001,.0003,.00005]:
  d=.0001
  measured=6*(contrast(d*d,sig,e)-contrast(0.,sig,e))/d**2
  exact=30*sig*e*(1+4*sig*e)/(m.pi*(1+sig*e)**6)
  assert abs(measured/exact-1)<2e-6
for y in np.linspace(.02,.97,77):
 d=.00003;u=lambda v:bump(v*v)
 z=(u(y+d)+u(y-d)-2*u(y))/d**2+(u(y+d)-u(y-d))/(d*y)
 assert abs(z-lap(y*y))<3e-6
print('77 radial Laplacians and six central divergence inputs checked')
for w in [.01,.15,.25,.33]:
 for c in [.05,.3,1,5,15]:
  D=quad(lambda y:2/m.sqrt(1+c*y**(3*(1+w))),0,1)[0]
  E=quad(lambda a:2/a**2/m.sqrt(1+c*a**(-3*(1+w))),1,np.inf)[0]
  assert abs(E/D-1)<1e-9 and 2/m.sqrt(1+c)<D<2
print('20 conformal distance quadratures using two variables')


def invert(mdim,dim,exhaustive):
 bits=list(product(range(mdim),repeat=dim))
 lengths=[len(bits)//dim+int(i<len(bits)%dim) for i in range(dim)]
 moduli=[1<<t for t in lengths]
 labels=[(i,k) for i,l in enumerate(lengths) for k in range(l)]
 def test(q,s):
  out=[0]*dim
  word=0
  for v,(r,(i,k)) in enumerate(zip(bits,labels)):
   inc=int(r[i]<s[i])
   y=((int(q[i])+inc)%moduli[i]>>k)&1
   word|=y<<v
   carry=(out[i]+inc)>>k
   out[i]|=(y^carry)<<k
  assert list(q)==out
  return word
 if exhaustive:
  for s in bits:
   assert len({test(q,s) for q in product(*(range(t) for t in moduli))})==2**len(bits)
 else:
  for i in range(250):test([int(rng.integers(t)) for t in moduli],rng.integers(mdim,size=dim))
invert(2,3,True);invert(3,2,True)
for mdim in [3,5]:invert(mdim,3,False)
print('All words at every offset for 2x2x2 and 3x3. Further 500 three-dimensional inversions at sides three and five.')
for g in np.linspace(.1,12,120):
 tail=gammaincc(1.5,g*g/8)
 assert abs(tail-(erfc(g/np.sqrt(8))+g/np.sqrt(2*m.pi)*np.exp(-g*g/8)))<1e-12
 assert tail<=2**1.5*np.exp(-g*g/16)
print('120 Gaussian tail comparisons')

