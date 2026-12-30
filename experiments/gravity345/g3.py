"""G3. Newtonian point masses on prescribed, rigidly rotating arms.
Compare Ross et al. arXiv:2107.00141, Eqs. (2),(4). Force per unit test mass.
Use G=1, first pair mass=1, observer range=1 unless specified.
"""
import csv
import numpy as np


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def rotor(theta, radius, total, imbalance, center):
    # Fixed radii. Unequal masses cause a rotating dipole about the bearing.
    u = np.column_stack((np.cos(theta),np.sin(theta),np.zeros_like(theta)))
    return (np.stack((center+radius*u,center-radius*u),axis=1),
            total*np.array([1+imbalance,1-imbalance])/2)


def exact(pos, mass, obs):
    s = obs-pos
    r = np.linalg.norm(s,axis=-1)
    a = -np.sum(mass[None,:,None]*s/r[...,None]**3,axis=1)
    T = np.sum(mass[None,:,None,None]*(3*s[..., :,None]*s[...,None,:]/r[...,None,None]**5
               -np.eye(3)/r[...,None,None]**3),axis=1)
    return a,T


def approx(pos, mass, obs):
    """Gradient of G[M/R + D.n/R^2 + (3 n.I.n - tr I)/(2 R^3)]."""
    R = np.linalg.norm(obs)
    n = obs/R
    dip = np.einsum("smi,m->si",pos,mass)
    I = np.einsum("smi,smj,m->sij",pos,pos,mass)
    In = I @ n
    tr = np.trace(I,axis1=1,axis2=2)
    return (-mass.sum()*n/R**2 + (dip-3*(dip@n)[:,None]*n)/R**3
            + (6*In + (3*tr-15*(In@n))[:,None]*n)/(2*R**4))


def harmonics(arr):
    """DC norm, then twice the Euclidean or Frobenius norm of Fourier coefficients."""
    z = np.fft.rfft(arr,axis=0)[:5].reshape(5,-1)/len(arr)
    return np.linalg.norm(z,axis=1)*[1,2,2,2,2]


def simulate(samples, radius, ratio, imbalance, degrees, obs):
    th = np.arange(samples)*(2*np.pi/samples)
    p,m = rotor(th,radius,1.,0.,0.)
    r,b = rotor(th+np.deg2rad(degrees),radius,ratio,imbalance,0.)
    pos, mass = np.concatenate((p,r),axis=1), np.r_[m,b]
    a,T = exact(pos,mass,obs)
    aq = approx(pos,mass,obs)
    M = 1+ratio
    row = dict(samples=samples, radius_over_range=radius, mass_ratio=ratio,
               internal_imbalance=imbalance, degrees=degrees)
    for name,val in (("force",a),("quad",aq),("tidal",T)):
        for k,mag in enumerate(harmonics(val)):
            row[f"{name}_{k}f"] = float(mag/M)
    row["relative_rms"] = float(np.sqrt(np.sum((a-aq)**2)/np.sum(a*a)))
    row["radial_2f"] = float(harmonics(a@obs)[2]/M)
    row["quad_radial_2f"] = float(harmonics(aq@obs)[2]/M)
    return row


def local(out):
    # Identical orientations, opposite centers. Inversion symmetry at midpoint.
    th = np.arange(1024)*2*np.pi/1024
    p,m = rotor(th,.2,1.,0.,np.array([.45,0.,0.]))
    pos, mass = np.concatenate((p,-p),axis=1), np.r_[m,m]
    rows = []
    for x in (0.,.0001,.02):
        a,T = exact(pos,mass,np.array([x,0.,0.]))
        rows.append(dict(offset=x,peak_force=np.linalg.norm(a,axis=1).max(),
                         force_2f=harmonics(a)[2],tidal_2f=harmonics(T)[2]))
        if x==0.:
            Gx = T[:,:,0]
        if x==.0001:
            assert np.linalg.norm(a/x-Gx)/np.linalg.norm(Gx)<1e-5
    assert rows[0]["peak_force"]<1e-12 and rows[0]["tidal_2f"]>1.
    assert rows[-1]["force_2f"]>.01
    write_csv(out/"g3_midpoint.csv",rows)
    return dict(midpoint_force=rows[0]["peak_force"],midpoint_T2=rows[0]["tidal_2f"],
                nearby_2f=rows[-1]["force_2f"])


def run(out):
    dirs = dict(plane=np.array([1.,0.,0.]), tilted=np.array([.6,0.,.8]),
                other=np.array([0.,.8,.6]), axis=np.array([0.,0.,1.]))
    cases = [(1.,0.),(.9,0.),(.99,0.),(1.,.2)]
    rows, selected = [], {}
    for radius in (.025,.05,.1,.2,.4,.6,.85):
        for name,obs in dirs.items():
            angles = range(181) if name=="plane" and radius==.2 else (0,45,89,90,91)
            for ratio,imb in cases:
                for angle in angles:
                    r = simulate(1024,radius,ratio,imb,angle,obs)
                    r["direction"] = name
                    rows.append(r)
                    selected[radius,name,ratio,imb,angle] = r
    write_csv(out/"g3_harmonics.csv",rows)
    ref = [simulate(n,.85,1.,0.,90,dirs["plane"]) for n in (32,64,128,256,512,1024,2048)]
    write_csv(out/"g3_refinement.csv",ref)
    assert abs(ref[-2]["force_4f"]-ref[-1]["force_4f"])<1e-10
    def at(angle, ratio=1., imb=0., radius=.2, direction="plane"):
        return selected[radius,direction,ratio,imb,angle]
    base, null = at(0),at(90)
    for angle in range(181):
        r = at(angle)
        for k in (2,4):
            key = f"force_{k}f"
            expected = abs(np.cos(np.deg2rad(k*angle/2)))
            assert abs(r[key]/base[key]-expected)<1e-11
    # Ross et al. Eq. 2 is the radial component for a coplanar x-axis detector.
    far = at(0,radius=.025)
    assert abs(far["quad_radial_2f"]/.025**2 - 9/4)<1e-11
    assert abs(far["radial_2f"]/.025**2 - 9/4)<.005
    assert null["force_0f"]>1 and null["force_4f"]>.001 and null["tidal_4f"]>.001
    assert null["tidal_2f"]<1e-12 and at(90,direction="axis")["force_4f"]<1e-12
    assert at(90,imb=.2)["force_1f"]>.01 and at(90,imb=.2)["force_2f"]<1e-12
    assert abs(at(90,.9)["force_2f"]/at(0,.9)["force_2f"]-1/19)<1e-12
    assert at(90,radius=.1)["relative_rms"] < null["relative_rms"]/12
    print("G3 unit range, G=1, T normalized by GM/R^3, force by GM/R^2, rows",len(rows))
    print("G3 in phase",base,"90 degrees",null,"near-source refinement",ref[-2:])
    return dict(null_2f=null["force_2f"]/base["force_2f"], static=null["force_0f"],
                remaining_4f=null["force_4f"], tidal_static=null["tidal_0f"],
                tidal_4f=null["tidal_4f"], one_degree=at(91)["force_2f"]/base["force_2f"],
                mismatch=at(90,.9)["force_2f"]/at(0,.9)["force_2f"],
                internal_1f=at(90,imb=.2)["force_1f"], axis_4f=at(90,direction="axis")["force_4f"],
                near_error=ref[-1]["relative_rms"], mid_error=null["relative_rms"],
                far_error=at(90,radius=.1)["relative_rms"], **local(out))
