"""Leading angular displacement, plotted on the undeformed sphere."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

r=np.sort(np.roots([10084154593020,-177695768250,-2845995777406,9871987125]))
ink='#16304A'
palette=LinearSegmentedColormap.from_list('displacement',['#244883','#78B9D8','#FBF8EA','#FBBA74','#AE3326'])
plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
    'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8CA8B7','font.size':10})
fig,axs=plt.subplots(2,3,figsize=(8.7,5.2))
fig.subplots_adjust(left=.1,bottom=.14,right=.99,top=.91,hspace=.08,wspace=.02)
axis=np.linspace(-1,1,500)
y,z=np.meshgrid(axis,axis)
x2=1-y*y-z*z
for row,(phase,label) in enumerate([(0,r'$\tau=0$'),(np.pi/3,r'$\tau=\pi/3$')]):
    for j,ratio in enumerate(r):
        a=axs[row,j]
        h=(x2-y*y)*(np.cos(phase)+ratio*(7*z*z-1)*np.cos(3*phase))
        im=a.imshow(np.where(x2>=0,h,np.nan),origin='lower',extent=(-1,1,-1,1),
                    cmap=palette,vmin=-1.55,vmax=1.55)
        a.contour(y,z,np.where(x2>=0,h,np.nan),levels=[0],colors=[ink],linewidths=.6)
        a.add_artist(plt.Circle((0,0),1,facecolor='none',edgecolor=ink,lw=.7))
        a.set(xlim=(-1.04,1.04),ylim=(-1.04,1.04),xticks=[],yticks=[])
        for spine in a.spines.values():spine.set_visible(False)
        if j==0:a.set_ylabel(label,rotation=0,ha='right',va='center',labelpad=10,fontsize=12)
        if row==0:a.set_title(f'$r={ratio:.6f}$',color=ink,pad=6,fontsize=12)
bar=fig.colorbar(im,cax=fig.add_axes([.30,.074,.49,.024]),orientation='horizontal',ticks=[-1.5,-1,-.5,0,.5,1,1.5])
bar.outline.set_linewidth(.5)
fig.savefig('profiles.png',dpi=200)
