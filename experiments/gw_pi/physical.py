"""Generate detector strain basis with LALSuite in an isolated Linux environment."""
import sys
if len(sys.argv)==1:
    import subprocess,tempfile
    with tempfile.TemporaryDirectory() as env:
        subprocess.run(["python3","-m","venv",env],check=True)
        py = env+"/bin/python"
        subprocess.run([py,"-m","pip","install","--only-binary=:all:","-q",
                        "lalsuite==7.26.16","numpy==2.2.6"],check=True)
        subprocess.run([py,__file__,"generate"],check=True)
    sys.exit()

import numpy as np
import lal
import lalsimulation as ls
from itertools import product

def mode(q,spin,inc,l,m,phase):
    pars = lal.CreateDict()
    modes = ls.SimInspiralCreateModeArray()
    for sign in (-1,1):
        ls.SimInspiralModeArrayActivateMode(modes,l,sign*m)
    ls.SimInspiralWaveformParamsInsertModeArray(pars,modes)
    m2 = lal.MSUN_SI*120/(1+q)
    plus,cross = ls.SimInspiralChooseFDWaveform(
        m2*q,m2,0.,0.,spin,0.,0.,spin,500e6*lal.PC_SI,np.deg2rad(inc),
        phase,0.,0.,0.,1.,30.,2048.,30.,pars,ls.IMRPhenomXHM)
    return np.stack([plus.data.data.copy(),cross.data.data.copy()])

params = list(product([2.,4.],[-.2,.3],[60.]))
params += list(product([2.15,4.15],[-.2,.3],[30.,85.]))
params += list(product([2.,4.],[-.2,.3],[30.,85.]))
out = dict(params=params)
gmst = lal.GreenwichMeanSiderealTime(lal.LIGOTimeGPS(1186741861))
for site,det in [("H1",lal.LHO_4K_DETECTOR),("L1",lal.LLO_4K_DETECTOR)]:
    out[site] = lal.ComputeDetAMResponse(lal.CachedDetectors[det].response,1.3,-.4,.6,gmst)
    print("ANTENNA",site,out[site])
waves = []
for p in params:
    row = []
    for l,m in [(2,2),(2,1),(3,3)]:
        a,b = [mode(*p,l,m,t) for t in (0.,np.pi/(2*m))]
        check = mode(*p,l,m,.37)
        err = np.linalg.norm(check-a*np.cos(.37*m)-b*np.sin(.37*m))/np.linalg.norm(check)
        assert err<1e-6,(p,m,err)
        row.extend([a,b])
    waves.append(row)
out["waves"] = np.array(waves)
print("WAVEFORMS",ls.__version__,out["waves"].shape,"orbital rotation check passed")
np.savez("physical.npz",**out)
