"""Post-pulse geometry. Recheck each release against the outgoing Minkowski cone."""
import csv, math
def velocity(p):
    return p/(1+p*p/2),p*p/(2+p*p)
def evaluate(row):
    x,p,z,X,P,Z=[float(row[k]) for k in ['x','p','z','rx','rp','rz']]
    dx,dz=X-x,Z-z
    vx,vz=velocity(P);cx,cz=velocity(p)
    rx=dx+vx*max(-dz,0)-cx*max(dz,0)
    rz=dz+vz*max(-dz,0)-cz*max(dz,0)
    gap=math.hypot(rx,rz)
    assert abs(gap-float(row['final_gap']))<1e-8
    approach=rx*(vx-cx)+rz*(vz-cz)
    a=dz-P*dx
    w=math.hypot(a,dx)-a
    t=dz+(1+P*P/2)*w
    assert abs(math.hypot(dx+P*w,dz+P*P*w/2)-t)<1e-7 and t>=0
    return gap,approach,80+w,t,math.sqrt(1-float(row['relative_gamma'])**-2)
with open('readout.csv','w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['trial','value','gap_m','separation_dot_relative_velocity_m','receiver_clock_ct_m','light_flight_ct_m','relative_speed_c'])
    for trial in ['gain','floor']:
        for r in csv.DictReader(open(trial+'.csv')):
            result=evaluate(r);wr.writerow([trial,next(iter(r.values())),*result])
            if trial=='floor' or r['fraction']=='1':print(trial,next(iter(r.values())),result)
from scipy.optimize import minimize_scalar
with open('timing.csv','w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['floor','B_m','all_stretches_lower_bound_m','optimal_stretch','best_receiver_ct_m'])
    for r in csv.DictReader(open('floor.csv')):
        d=float(r['rx'])-float(r['x'])
        B=float(r['rp'])*d-float(r['rz'])+float(r['z'])
        assert B>0
        def arrival(l):return 80*l+B/l+math.hypot(B/l,d)
        assert abs(arrival(1)-evaluate(r)[2])<1e-7
        opt=minimize_scalar(arrival,bounds=(.001,50),method='bounded')
        bound=2*math.sqrt(160*B)
        assert opt.success and opt.fun>=bound>120
        wr.writerow([r['floor'],B,bound,opt.x,opt.fun])
