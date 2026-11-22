# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy","scipy","matplotlib"]
# ///
"""Compare body trajectories and pressure on a common, unshifted clock."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

POS=('paddle_x','paddle_y','paddle_roll','cork_y','cork_x','cork_z')
LOAD=('force_x','force_y','torque')
TIME=.03*np.arange(1,361)
FREE=TIME>6.600001
DRIVE=TIME<=.720001


def sample(raw,t):
    ts=np.r_[0,raw['time']]
    if ts[-1]<t[-1]-1e-8:raise ValueError('incomplete trajectory')
    out={}
    for key in raw.dtype.names[1:]:
        if key in POS:
            out[key]=PchipInterpolator(ts,np.r_[0,raw[key]])(np.minimum(t,ts[-1]))
        else:
            # Conservatively rebin the native interval-average pressure.
            integ=np.r_[0,np.cumsum(np.diff(ts)*raw[key])]
            out[key]=np.diff(np.interp(np.r_[0,t],ts,integ))/np.diff(np.r_[0,t])
    return out


def maximum(x):
    return float(np.max(abs(x)))


def compare(a,b,mask=FREE):
    def vector(fields):
        return max(np.linalg.norm(np.stack([(a[k]-b[k])[mask] for k in fields]),axis=0))*1000
    return dict(paddle_center_mm=vector(POS[:2]),cork_center_mm=vector(POS[3:]),
                paddle_roll_mrad=maximum((a['paddle_roll']-b['paddle_roll'])[mask])*1000)


def torque(a,b,mask,key='torque'):
    x,y=a['torque'][mask],b[key][mask]
    return dict(aspect_peak_Nm=maximum(x),reference_peak_Nm=maximum(y),
                max_abs_difference_Nm=maximum(x-y),relative_rms=float(np.linalg.norm(x-y)/np.linalg.norm(y)))


def report(directory,destination):
    raw=lambda f: np.genfromtxt(directory/(f+'.csv'),delimiter=',',names=True)
    aspect=sample(raw('aspect'),TIME); ref=sample(raw('refined'),TIME)
    atol=1.e-8
    dense=np.arange(1,3601)*.003; free=dense>6.600001
    ad,rd=[sample(raw(f),dense) for f in ('aspect','refined')]
    archive={'time_s':TIME}
    for name,record in [('aspect',aspect),('reference',ref)]:
        archive.update({name+'_'+k:record[k] for k in (*POS,*LOAD)})
    info=dict(pool_m=[12,5,2],drive_m=.1,release_s=6.6,end_s=10.8,load_bin_s=.03,
              trajectory_sampling_s=.003,phase_alignment_s=0,
              trajectory_max_error_free=compare(ad,rd,free),trajectory_max_error_full=compare(ad,rd,dense>0),
              free_torque=torque(aspect,ref,FREE),drive_torque=torque(aspect,ref,DRIVE),
              peak_after_release={},controls={},sensitivity={})
    for name,record in [('aspect',ad),('reference',rd)]:
        info['peak_after_release'][name]=dict(
            paddle_center_from_rest_mm=1000*max(np.hypot(record['paddle_x'][free],record['paddle_y'][free])),
            cork_across_from_rest_mm=1000*maximum(record['cork_z'][free]),
            cork_across_min_mm=float(1000*min(record['cork_z'][free])),
            cork_across_max_mm=float(1000*max(record['cork_z'][free])),
            paddle_roll_mrad=1000*maximum(record['paddle_roll'][free]))
    for name in ('quiet','quiet-ref'):
        zero=raw(name)
        info['controls'][name]=max(maximum(zero[k]) for k in (*POS,*LOAD))
        assert info['controls'][name]==0
    for name in ('coarse','fine','moved','aspect-half','aspect-finer'):
        if not (directory/(name+'.csv')).exists():continue
        other=sample(raw(name),TIME)
        info['sensitivity'][name]=compare(other,aspect if name.startswith('aspect') else ref)
        info['sensitivity'][name]['direct_torque_free_relative_rms']=torque(aspect,other,FREE)['relative_rms']
    if (directory/'drive-torque.csv').exists():
        subset=sample(raw('drive-torque'),TIME[DRIVE])
        x={k:v[DRIVE] for k,v in aspect.items()}
        info['independent_drive_virtual_work']=torque(x,subset,slice(None),'torque_virtual_work')
    for name,short,longfile in [('aspect',aspect,'aspect-long'),('reference',None,'long')]:
        if not (directory/(longfile+'.csv')).exists():continue
        if short is None:
            if not (directory/'control12.csv').exists():continue
            short=sample(raw('control12'),TIME)
            for k in POS:archive['reference_control12_'+k]=short[k]
        long=sample(raw(longfile),TIME)
        info['controls'][name+'_12m_minus_24m_peak_free']=compare(short,long)
        info['controls'][name+'_12m_minus_24m_peak_free']['cork_sideways_mm']=1000*maximum((short['cork_z']-long['cork_z'])[FREE])
        for k in POS:archive[name+'_24m_'+k]=long[k]
    for filename in ('wall','wall-half','wall60','wall120'):
        path=directory/(filename+'.json')
        if path.exists():info[filename]=json.loads(path.read_text())
    assert info['trajectory_max_error_free']['cork_center_mm']<1 and info['trajectory_max_error_free']['paddle_center_mm']<1
    assert info['free_torque']['relative_rms']<.05 and info['peak_after_release']['aspect']['cork_across_from_rest_mm']>1
    assert np.max(abs(aspect['paddle_x'][(TIME>.72+atol)&(TIME<6.6)]))<atol
    destination.mkdir(exist_ok=True,parents=True)
    (destination/'pool-release-comparison.json').write_text(json.dumps(info,indent=2)+'\n')
    with gzip.GzipFile(destination/'pool-release-traces.csv.gz','wb',mtime=0) as f:
        np.savetxt(f,np.column_stack(list(archive.values())),header=','.join(archive),comments='',delimiter=',',fmt='%.11g')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,3,figsize=(11.5,3.8),layout='constrained')
    titles=['Paddle center after release','Cork across the pool','Water torque on the free paddle']
    for record,name,color,style in ((ref,'Independent 3D solve','#183a4a','-'),(aspect,'Aspect','#b54e22','--')):
        at=TIME>=6.6-1e-10
        axes[0].plot(record['paddle_x'][at]*1000,record['paddle_y'][at]*1000,style,color=color,label=name)
        axes[1].plot(TIME[at],record['cork_z'][at]*1000,style,color=color)
        axes[2].plot(TIME[FREE],record['torque'][FREE],style,color=color)
    for ax,title in zip(axes,titles):
        ax.set_title(title,fontsize=11,loc='left',weight='bold');ax.grid(alpha=.2)
        ax.spines[['right','top']].set_visible(False)
    axes[0].set(xlabel='Along pool (mm)',ylabel='Vertical (mm)',aspect='equal')
    axes[1].set(xlabel='Time from stroke start (s)',ylabel='Across pool (mm)')
    axes[2].set(xlabel='Time from stroke start (s)',ylabel='Torque (N·m)')
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='outside upper center',ncols=2,frameon=False)
    fig.savefig(destination/'pool-release-comparison.png',dpi=150)
    plt.close(fig)
    print(json.dumps(info,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('directory',type=Path);p.add_argument('destination',type=Path)
    args=p.parse_args();report(args.directory,args.destination)
