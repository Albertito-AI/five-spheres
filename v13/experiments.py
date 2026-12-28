import os
os.environ["SOURCE_DATE_EPOCH"]="1798416000"
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import itertools
from matplotlib.patches import Circle, FancyBboxPatch
ink='#152d42'
red='#aa4325'
grey='#d2dce0'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.0,'text.color':ink,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,'axes.titlecolor':ink,'axes.titlesize':10,'axes.titleweight':'bold','axes.titlepad':9,'pdf.fonttype':42})
def frame(w=2.58):
    f,ax=plt.subplots(1,2,figsize=(7.25,w))
    f.subplots_adjust(left=.075,right=.974,top=.835,bottom=.20,wspace=.40)
    return f,*ax
def save(f,n):
    f.savefig(n+'.pdf',bbox_inches='tight',pad_inches=.09,metadata={'CreationDate':None,'ModDate':None})
    plt.close(f)
def line(a,x,y,label,col):
    a.plot(x,y,lw=2,c=col,label=label)
    a.grid(axis='y',color=grey,alpha=.75)
from tensorcheck import test_tensor
sea='#00635c'
f,ax,b=frame(2.47)
ax.remove()
a=f.add_axes([0,.02,.46,.96],projection='3d')
a.view_init(22,-55)
for i in range(3):
    for j,k in itertools.product([0,1],repeat=2):
        arr=np.roll([[0,1],[j,j],[k,k]],i,axis=0)
        a.plot(*arr,color=ink,lw=1.1)
t=np.linspace(0,2*np.pi,90)
for u in np.linspace(0,.42,13):
    a.plot(.5+u*np.cos(t),.5+u*np.sin(t),np.full(len(t),.91-u),color=sea,lw=.8)
a.plot([0,.5],[0,.5],[0,.5],lw=2.4,color=red)
a.set_box_aspect((1,1,1),zoom=1.21)
a.set_axis_off()
v=np.linspace(2,14,120)
cut=4+2*np.sqrt(3)
line(b,v,1-1/v,'Past diameter',sea)
b.axhline(np.sqrt(3)/2,color=red,lw=1.6)
b.plot(cut,np.sqrt(3)/2,'o',c=ink)
b.set(xticks=[2,cut,14],xticklabels=['2','7.464…','14'],xlabel=r'Period in gap units $\ell$',title='Distance / period',ylim=(.47,1.0))
b.text(11,.785,'Torus',color=red)
b.text(3.35,.565,'Past',color=sea)
save(f,'front')
f,a,b=frame()
u=np.linspace(0,1,901)
line(a,u,(19*u*u-14*u+3)/32,'',sea)
a.plot(7/19,1/76,'o',c=red)
a.set(xlabel=r'$u=(e\cdot s)^2$',title='Angular mean square',xlim=(0,1),ylim=(0,.27))
a.text(.37,.061,'1/76',ha='center',color=red)
t=np.array([0.,1.])
b.axhspan(.39,.61,color='#e5efed')
b.plot(t-.5,t,c=sea,lw=2);b.plot(.5-t,t,c=red,lw=2)
b.text(-.5,.86,'−s',color=red); b.text(.4,.86,'+s',color=sea)
b.set(xlabel='Position along the ray',ylabel='Time',title='Opposite directions',ylim=(0,1),yticks=[0,.5,1])
save(f,'angles')
f,ax=plt.subplots(figsize=(7,2.15))
x=np.linspace(0,1,1201)
def bump(t):
    return np.maximum(1-np.abs(t)/.087,0)
k=bump(x)+bump(1-x)
neg=bump(x-.5)
ax.fill_between(x,-neg,0,color=red,alpha=.13)
ax.axvspan(.37,.63,color='#eee8db',zorder=-2)
ax.axhline(0,color=ink,lw=.65)
line(ax,x,k-neg,'Corrected',red)
line(ax,x,k,'Original',sea)
ax.text(.50,.52,'Unobserved',ha='center')
ax.set(xlim=(0,1),ylim=(-1.1,1.15),xlabel='Displacement in units of a full diagonal period',ylabel='Relative covariance')
ax.legend(frameon=False,ncol=1,loc='lower left')
save(f,'charge')
test_tensor()
rng=np.random.default_rng(102)
for i in range(20):
    s=rng.normal(size=3);s/=np.linalg.norm(s)
    e=rng.normal(size=3);e/=np.linalg.norm(e)
    r=np.cross(s,e);r/=np.linalg.norm(r)
    t=np.linspace(0,2*np.pi,256,endpoint=False)
    z=np.cos(t)[:,None]*r+np.sin(t)[:,None]*np.cross(s,r)
    D=np.eye(3)-z[:,:,None]*z[:,None,:]
    v=D@e
    T=v[:,:,None]*v[:,None,:]-.5*(v@e)[:,None,None]*D
    assert np.max(np.abs(T.trace(axis1=1,axis2=2)))<1e-12
    assert np.max(np.abs(np.einsum('nij,nj->ni',T,z)))<1e-12
    u=(e@s)**2
    assert abs(np.mean((s@T@s)**2)-(19*u*u-14*u+3)/32)<1e-12
print('20 orientations x 256 azimuths verified, critical period',cut)
for side in [4,6,8]:
    h=rng.normal(size=(side,side,side,7))
    vt=np.var(h.mean(axis=(0,1,2)))
    c=h.reshape(-1,7)
    cp=c-c.mean(0)
    assert np.max(np.abs(cp.mean(0)))<1e-12
    assert abs(np.mean(np.cov(c,bias=True)-np.cov(cp,bias=True))-vt)<1e-12
    y=np.arange(side**3)
    Z=np.eye(len(y))-np.ones((len(y),len(y)))/len(y)
    assert np.allclose(Z@Z.T,Z) and np.allclose(Z@np.ones(len(y)),0)
print('Three finite grids verified for the average shift and exact homogeneous projection.')
