"""Actual errors (floating point) of the densities of the certified computation, against a reference solution on a mesh adapted to the orbit
of f_L(1).  Usage: python3 mesh_errors.py FOLDER, where FOLDER contains orbitmesh.py and flmodel.py (folder adapted_mesh of the supplement
to "Sharp regularity of invariant densities and higher-order response for expanding Lorenz maps").  Writes ../runs/mesh_errors.json and the coarse copy
../runs/rho28/v_sub.npy of the functions v_X, v_Y."""
import json, os, pathlib, sys
import numpy as np
os.chdir(pathlib.Path(__file__).resolve().parent); sys.path.insert(0, os.path.abspath(sys.argv[1]))
import flmodel
from orbitmesh import OrbitMesh
M = OrbitMesh(flmodel.famB(), D=0, P=12); M.solve(verbose=True); h0 = M.deriv(0); R = '../runs/rho28/'; out = {}
g = np.array([-np.sqrt(.6), 0, np.sqrt(.6)]); wt = np.array([5, 8, 5]) / 18.0
for l in range(12, 23):
    N = 2 ** l; fn = R + 'w_%d.bin' % N
    if not os.path.exists(fn): print('missing', fn); continue
    w = np.fromfile(fn); d = 2.0 / N; w = w / (d * w.sum()); tot = 0
    for a in range(0, N // 2, 1 << 17):
        k = np.arange(a, min(a + (1 << 17), N // 2)); x = (k[:, None] + .5 + .5 * g) * d; ww = w[N // 2 + k][:, None] * (.5 - .5 * g) + w[N // 2 + k + 1][:, None] * (.5 + .5 * g)
        tot += (np.abs(np.asarray(M.evaluate(h0, x.ravel()), dtype=float).reshape(x.shape) - ww) @ wt).sum() * d
    out[str(N)] = float(2 * tot); print(l, out[str(N)])
json.dump(out, open('../runs/mesh_errors.json', 'w'), indent=1)
v = R + 'v_4194304.bin'
if os.path.exists(v): np.save(R + 'v_sub.npy', np.fromfile(v).reshape(2, -1)[:, ::2048]); print('v_sub.npy written')
