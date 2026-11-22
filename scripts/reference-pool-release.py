# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "scipy", "gmsh", "threadpoolctl", "cvxopt"]
# ///
"""Coupled tetrahedral reference with free paddle surge/heave/roll and cork heave/surge/sway."""
import argparse
import importlib
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

fem = importlib.import_module('reference-pool-wave')
COLUMNS = 'time,paddle_x,paddle_y,paddle_roll,cork_y,cork_x,cork_z,force_x,force_y,torque,torque_virtual_work'


def simulate(tank, dt, release, end, quiet):
    n = tank.n
    dry = tank.dry
    # Canonical momenta include fluid impulse. Cork heave has hydrostatic restoring force.
    y = np.zeros(2*n + 12)
    def evaluate(state, travel, speed, free, time, measure=False):
        eta, psi = state[:n], state[n:2*n]
        q, momentum = state[-12:-6], state[-6:]
        i = np.clip(travel*10, 0, 1)*(tank.knots-1)
        lo = min(int(i), tank.knots-2)
        poses = [(tank.poses[j], w) for j, w in ((lo,1-(i-lo)), (lo+1,i-lo)) if w>1e-12]
        if free and len(tank.free_poses)>1:
            phase=np.clip((time-release)/(end-release),0,1)*(len(tank.free_poses)-1)
            lo=min(int(phase),len(tank.free_poses)-2)
            poses=[(tank.free_poses[j],w) for j,w in ((lo,1-(phase-lo)),(lo+1,phase-lo)) if w>1e-12]
        matrix = sum(w*p.A for p,w in poses)*fem.RHO + np.diag(dry)
        impulse = sum(w*(p.C.T@psi) for p,w in poses)*fem.RHO
        if free:
            v = np.linalg.solve(matrix, momentum - impulse)
        else:
            vb = fem.DIRECTION*speed
            vc = np.linalg.solve(matrix[3:,3:], momentum[3:] - impulse[3:] - matrix[3:,:3]@vb)
            v = np.r_[vb,vc]
        flux, correction = 0., np.zeros(3)
        for pose, weight in poses:
            dy, corr = pose.field(psi, v, free or measure)
            flux += weight*dy
            correction += weight*corr
        dp = np.zeros(6)
        dp[3] = -fem.RHO*fem.G*fem.SIDE**2*q[3]
        if free:
            dp[:3] = correction
        rate = np.r_[tank.surface_solve(flux), -fem.G*eta, v, dp]
        fluid_impulse = impulse+(matrix-np.diag(dry))@v
        adjust=0. if free else speed**2*sum(w*p.energy_torque_adjustment for p,w in poses)
        return rate, fluid_impulse, correction, adjust

    now = travel = speed = 0.; rows=[]
    last_impulse = np.zeros(6); last_corr = np.zeros(3); last_adjust=0.
    for length, sign, free in [(.18,1,False),(.18,-1,False),(.18,-1,False),(.18,1,False),
                                (release-.72,0,False),(end-release,0,True)]:
        count = round(length/dt)
        if not count: continue
        h = length/count
        accel = sign*(0 if quiet else .1/.18**2)
        if free:
            # Removing a constraint cannot kick either body.
            y[-6:-3] = last_impulse[:3]
        rate, _, _, _ = evaluate(y, travel, speed, free, now)
        for _ in range(count):
            mid = travel+h*speed/2+h*h*accel/8; finish=travel+h*speed+h*h*accel/2
            vm=speed+h*accel/2; ve=speed+h*accel
            b=evaluate(y+h*rate/2,mid,vm,free,now+h/2)[0]
            c=evaluate(y+h*b/2,mid,vm,free,now+h/2)[0]
            d=evaluate(y+h*c,finish,ve,free,now+h)[0]
            y+=h/6*(rate+2*b+2*c+d)
            now+=h;travel=finish;speed=ve
            rate,impulse,corr,adjust=evaluate(y,travel,speed,free,now,True)
            load=-(impulse[:3]-last_impulse[:3])/h+(last_corr+corr)/2
            rows.append([now,*y[-12:-6],*load,load[2]+(last_adjust+adjust)/2])
            last_adjust=adjust
            last_impulse,last_corr=impulse,corr
    return np.array(rows)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('output');p.add_argument('--resolution',type=float,default=.65)
    p.add_argument('--length',type=float,default=12);p.add_argument('--dt',type=float,default=.015)
    p.add_argument('--release',type=float,default=6.6);p.add_argument('--end',type=float,default=10.8)
    p.add_argument('--blade-scale',type=float,default=1.);p.add_argument('--quiet',action='store_true')
    p.add_argument('--geometry-pilot',help='independent reference trajectory used for seven free-phase pose updates')
    args=p.parse_args()
    with threadpool_limits(limits=1):
        start=perf_counter()
        extra=[]
        if args.geometry_pilot:
            pilot=np.genfromtxt(args.geometry_pilot,delimiter=',',names=True)
            times=np.linspace(args.release,args.end,8)[1:]
            extra=np.stack([np.interp(times,pilot['time'],pilot[name]) for name in ('paddle_x','paddle_y','paddle_roll')],axis=1)
        tank=fem.Tank(fem.fixture(),args.length,args.resolution,3,2,args.blade_scale,True,extra,True)
        rows=simulate(tank,args.dt,args.release,args.end,args.quiet)
        assert np.isfinite(rows).all()
        np.savetxt(args.output,rows,delimiter=',',header=COLUMNS,comments='')
        print('nodes/elements/surface DOFs/blade/cork facets',tank.shape,'elapsed s',round(perf_counter()-start,1))
