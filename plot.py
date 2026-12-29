"""Plot the two finite examples using (4) and mark the certified samples."""
import numpy as np
from scipy.special import spence
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def line(eta,x):
    z=x*np.exp(-eta)
    y=x*np.exp(eta)
    q=z/(-np.expm1(-2*eta))
    a=-np.expm1(-z)
    b=-np.expm1(-y)
    return -q*(np.log(a)+np.log(b))-2*(q/x)**2*(spence(a)-spence(b))

fig,axes=plt.subplots(1,2,figsize=(7.6,2.55),sharey=True)
for ax,ratio,n,stop in zip(axes,[16,32],[2,3],[7,12]):
    eta=np.linspace(.001,stop,1001)
    z=np.array([.02,.05,.30,.65,1]) if n==2 else np.log(2)/32.**(np.arange(-1,6)/2)
    p=np.log(5/z)
    total=np.zeros_like(eta)
    points=np.zeros_like(p)
    for j in range(n):
        x=5*ratio**j
        val=line(eta,x)
        total+=val
        points+=line(p,x)
        ax.plot(eta,val,color='#9aabb9',lw=1.2,ls=(0,(3,2)))
    ax.plot(eta,total,color='#056457',lw=2.3)
    ax.scatter(p,points,color='#bf5b19',edgecolor='white',linewidth=.75,s=30,zorder=5)
    ax.set_title("Two lines" if n==2 else "Three lines",loc='left',fontsize=11,
                 color='#162f4c',weight="bold")
    ax.set_xlabel("Rapidity",fontsize=10)
    ax.set_ylim(0,.69)
    ax.set_xlim(0,stop)
    ax.set_yticks([0,.2,.4,.6])
    ax.set_xticks(np.arange(0,stop+.01,1 if n==2 else 2))
    ax.tick_params(axis='both',length=0,labelsize=9,pad=5,labelcolor='#42596e')
    ax.grid(axis='y',color='#e3e8ed',lw=.75)
    ax.set_axisbelow(True)
    ax.spines[['right','top','left']].set_visible(False)
    ax.spines['bottom'].set_color('#bbc8d2')
axes[0].set_ylabel("Scaled drag",fontsize=10)
fig.subplots_adjust(left=.093,right=.985,bottom=.22,top=.85,wspace=.1)
fig.savefig('peaks.png',dpi=220)
