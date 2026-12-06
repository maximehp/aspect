"""Draw the measured same-input curves. Use MPLCONFIGDIR in temporary storage."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from fair_summary import rows
data=list(rows(Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('fair.csv')))
fig,axes=plt.subplots(1,3,figsize=(15.2,6.7))
fig.subplots_adjust(left=.063,right=.98,bottom=.245,top=.738,wspace=.29)
fig.text(.033,.937,'What changes when every method receives the aperture?',fontsize=19,weight='bold',color='#142e40')
fig.text(.034,.891,'Apple M5 Pro   /   native 3840 × 2160 launches   /   measured GPU service per prepared queue   /   lower and farther left is better',fontsize=10.5)
styles=[('Hardware','Trace every site','#b05621','o'),('Mask','Test supplied mask','#a97e21','v'),('N','Previous 36','#6775bd','s'),
        ('Warp','Conditional sample','#93619f','D'),('Trig','Ring moment','#137a67','o'),('Snap','Merged fan + zones','#21598d','^')]
for ax,(room,title) in zip(axes,[('town','Truck Town'),('second','Country Kitchen'),('sponza','Sponza')]):
    group={r['mode']:r for r in data if r['scene']==room and r['family']=='direct' and r['ref']=='Deep'}
    for tag,label,color,marker in styles:
        sub=sorted([r for k,r in group.items() if k.startswith(tag) and k[len(tag):].isdigit()],key=lambda r:int(r['mode'][len(tag):]))
        if tag=='Snap':
            sub=[r for r in data if r['scene']==room and r['ref']=='Deep' and r['family']=='snap' and r['mode'] in ('Snap22_8','Snap42_8','Snap63_32')]
        ax.plot([r['ms'] for r in sub],[r['rms'] for r in sub],label=label,color=color,lw=1.6,alpha=.95,marker=marker,markersize=4,ls='none' if tag=='Snap' else '-')
        for r in sub:
            ax.scatter(r['ms'],r['rms'],s=33,marker=marker,facecolor='white' if r['lost']+r['added']+r['negative'] else color,edgecolor=color,zorder=3)
    ax.set_xscale('log');ax.set_yscale('log')
    ax.set_title(title,loc='left',fontsize=14,weight='bold',pad=12)
    ax.set_xlabel('GPU milliseconds',fontsize=10,labelpad=6)
    ax.grid(alpha=.23,which='major');ax.spines[['top','right']].set_visible(False)
    ax.axhline(group['Trig64']['split'],lw=.9,ls='--',color='#73777a')
axes[0].set_ylabel('Linear RGB RMS error',fontsize=10)
fig.legend(*axes[0].get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.025,.872),ncol=6,frameon=False,fontsize=9.6)
fig.text(.034,.116,'Open markers indicate a missed or added positive contribution, or negative light. Dashed lines show half-split RMS from two 65,536-site hardware estimates.',fontsize=9)
fig.text(.034,.077,'The curves exclude discovery, packing, scatter and rejected calls. The eligible class covers 0.081% of requests in Town, 0.189% in Kitchen and 2.694% in adapted Sponza across the two poses.',fontsize=9)
fig.text(.034,.038,'See FAIR.md for peak errors, alternative controls, actual secondary transfer and external comparisons. Godot point lighting cannot express this finite-source operation.',fontsize=9)
fig.savefig(sys.argv[1],dpi=137)
