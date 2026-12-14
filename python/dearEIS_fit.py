"""
dearEIS_fit.py

Independent CNLS fits of the Cole model with pyimpspec (the fitting
engine of DearEIS), used by cnls_verification_DearEIS.m.

Circuit R(RQ): R_0 = Rinf, R_1 = R1, Q: Y = C, n = alpha
(Z = Rinf + R1 / (1 + R1 C (j w)^alpha)).
For every dataset and method ('leastsq', 'least_squares') a fit is
started from each of the 100 initial values in starts.csv;
weight 'unity' (no weighting), max_nfev = 3000, default limits of
pyimpspec (R >= 0, 1e-24 <= Y <= 1e6, 0 <= n <= 1), other settings
default.

usage: python dearEIS_fit.py <datasets.csv> <starts.csv> <out.csv> <versions.txt>
  datasets.csv : name,file   (file: frequency [Hz], Re Z [Ohm], Im Z [Ohm])
  starts.csv   : Rinf0,R10,C0,alpha0 (100 rows, no header)
"""
import csv
import sys
import warnings
from importlib import metadata

import numpy as np


def version(pkg):
    try:
        return metadata.version(pkg)
    except Exception:
        return "not installed"


def main():
    if len(sys.argv) != 5:
        print("usage: dearEIS_fit.py <datasets.csv> <starts.csv> <out.csv> <versions.txt>")
        return 2
    try:
        from pyimpspec import DataSet, parse_cdc, fit_circuit
    except Exception as ex:
        print("PYIMPSPEC_NOT_AVAILABLE:", ex)
        return 3
    warnings.filterwarnings("ignore")

    ds_file, starts_file, out_file, ver_file = sys.argv[1:5]
    with open(ds_file) as fh:
        datasets = list(csv.DictReader(fh))
    P0 = np.loadtxt(starts_file, delimiter=",", ndmin=2)

    with open(ver_file, "w") as fv:
        for pkg in ("pyimpspec", "deareis", "lmfit", "scipy", "numpy"):
            fv.write(f"{pkg}: {version(pkg)}\n")
        fv.write(f"python: {sys.version.split()[0]}\n")

    with open(out_file, "w") as fo:
        fo.write("FIT,dataset,method,start,success,nfev,Rinf,R1,C,alpha\n")
        for d in datasets:
            data = np.loadtxt(d["file"], delimiter=",", ndmin=2)
            ds = DataSet(frequencies=data[:, 0], impedances=data[:, 1] + 1j * data[:, 2], label=d["name"])
            for method in ("leastsq", "least_squares"):
                for j, p0 in enumerate(P0, start=1):
                    c = parse_cdc("R(RQ)")
                    el = c.get_elements()
                    el[0].set_values(R=p0[0])
                    el[1].set_values(R=p0[1])
                    el[2].set_values(Y=p0[2], n=p0[3])
                    try:
                        fit = fit_circuit(c, ds, method=method, weight="unity", max_nfev=3000, num_procs=1)
                        m = fit.minimizer_result
                        v = [p.value for p in m.params.values()]
                        fo.write(f"FIT,{d['name']},{method},{j},{int(bool(m.success))},{m.nfev},"
                                 f"{v[0]:.12g},{v[1]:.12g},{v[2]:.12g},{v[3]:.12g}\n")
                    except Exception:
                        fo.write(f"FIT,{d['name']},{method},{j},0,0,nan,nan,nan,nan\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
