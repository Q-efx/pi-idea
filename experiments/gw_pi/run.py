"""Conditional odd-mode recovery in Livingston strain, post-whitening injections."""
import os
import subprocess
import sys
import json
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
if __name__ == "__main__" and "--hdf" not in sys.argv:
    subprocess.run(["uv", "run", "--no-project", "--python", "3.12",
                    "--with", "numpy==2.5.4", "--with", "h5py",
                    "python", "-u", __file__, "--hdf"], check=True)
    sys.exit()

try:
    import orx_run as orx
except Exception:
    class Off:
        def __getattr__(self, name): return self
        def __call__(self, *args, **kwargs): return self
        def __enter__(self): return self
        def __exit__(self, *exc): return False
    orx = Off()

import h5py
import numpy as np
import detect as d
import robust

FS = 4096
SIZE = FS * 32
METHODS = ["matched", "joint", "joint_clip"]
COLS = [robust.METHODS.index(m) for m in METHODS]


def prepare():
    path = Path(os.getenv("GW_DATA", "D:/pi-idea")) / "L-L1_LOSC_4_V2-1126257414-4096.hdf5"
    with h5py.File(path) as f:
        s = f["strain/Strain"]
        assert s.attrs["Xspacing"] == 1/FS and s.attrs["Xstart"] == 1126257414
        assert np.all(f["quality/simple/DQmask"][:] & 127 == 127)
        inj = f["quality/injections/Injmask"][:]
        assert np.all(inj & 3 == 3)
        print("INPUT", path.name, s.shape, "DQ 127, injection masks", np.unique(inj))
        raw = s[:].reshape(128, SIZE)
    assert np.isfinite(raw).all()
    ids = np.random.default_rng(20261230).permutation(np.r_[0:63,65:128])
    print("SPLIT 32s blocks PSD/cal/test", ids[:18], ids[18:72], ids[72:])
    # Median periodogram, estimated only on reserved blocks. Suppress drift.
    win = np.hanning(SIZE)
    power = abs(np.fft.rfft(raw[ids[:18]] * win))**2 / (win @ win)
    gain = np.sqrt(np.log(2) / np.median(power, axis=0))
    gain[:32*30] = 0
    taper = np.ones(SIZE)
    taper[:FS] = np.hanning(2*FS)[:FS]
    taper[-FS:] = taper[:FS][::-1]

    def whiten(i):
        y = np.fft.irfft(np.fft.rfft(raw[i]*taper)*gain)
        return y[FS:-FS].reshape(160,d.N)

    scale = np.median(abs(np.stack([whiten(i) for i in ids[:18]]))) / .67448975
    noise = np.stack([whiten(i) for i in ids[18:]]) / scale
    print("NOISE robust sigma, RMS, max", np.median(abs(noise))/.67448975,
          noise.std(), abs(noise).max())
    return noise


def evaluate(noise, progress):
    ops = d.build_bank()
    def scores(i, condition, injection):
        return d.batch(23000+i,160,condition,injection,ops,robust.score,
                       real_noise=noise[i])[0][:,COLS]
    summary = {}
    for j, condition in enumerate(("white","modulation")):
        label = ("aligned","modulated")[j]
        null, test = [], []
        for i in range(108):
            null.append(scores(i,condition,"0"))
            if i >= 54:
                test.append(scores(i,condition,"q3"))
            progress.step(108*j+i+1)
        cal, blank = np.split(np.array(null),2)
        test = np.array(test)
        assert np.isfinite(null).all() and np.isfinite(test).all()

        def measure(c,b,t):
            k = int(d.FAR*54*160)
            cut = np.partition(c.reshape(-1,3),-k-1,axis=0)[-k-1]
            return cut, (b>cut).sum((0,1)), (t>cut).sum((0,1))

        cut, false, hits = measure(cal,blank,test)
        rng = np.random.default_rng(413)
        differences = []
        for _ in range(1000):
            a,z = rng.integers(54,size=(2,54))
            _,f,h = measure(cal[a],blank[z],test[z])
            differences.append((h[2]-h[:2])/8640)
        ci = np.quantile(differences,[.025,.975],axis=0)
        print("CLIPPED minus matched/joint 95% block intervals",label,ci.tolist())
        for m,name in enumerate(METHODS):
            row = dict(case=label,method=name,trials=8640,threshold=float(cut[m]),
                       hits=int(hits[m]),false=int(false[m]),rate=float(hits[m]/8640),
                       false_alarm=float(false[m]/8640))
            print("RESULT",json.dumps(row,allow_nan=False))
            progress.row("recovery",**row)
            summary[label+"_"+name] = row["rate"]
    progress.step(216,**summary)
    print("SUMMARY",json.dumps(summary))


if __name__ == "__main__":
    print("L1 real noise, q3 post-whitening, rho2=30, clip=2, no synthetic bursts, FAR=1%, h5py",h5py.__version__)
    p = orx.progress(total=1,phase="setup",unit="recording")
    data = prepare()
    p.step(1)
    with p.phase("recovery",total=216,unit="blocks") as r:
        evaluate(data,r)
