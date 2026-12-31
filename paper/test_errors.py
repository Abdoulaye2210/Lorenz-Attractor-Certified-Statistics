"""Actual errors (floating point) for the maps with a known density: ||h_beta - w||_1, and max |v - v_X| at the nodes for beta = 3.  Writes ../runs/test_errors.json"""
import json, os, pathlib, numpy as np
from scipy.special import beta as Beta, digamma
os.chdir(pathlib.Path(__file__).resolve().parent); R = '../runs/'; out = {}; g = np.array([-np.sqrt(.6), 0, np.sqrt(.6)]); wt = np.array([5, 8, 5]) / 18.0
for b in (2, 3, 4):
    cb = 1 / Beta(.5, b + 1); h = lambda x: cb * np.clip(1 - x * x, 0, None) ** b
    for l in (12, 14, 16, 18, 20):
        N = 2 ** l; w = np.fromfile(R + 'exact_%d/w_%d.bin' % (b, N)); d = 2.0 / N; w = w / (d * w.sum()); k = np.arange(N // 2); x = (k[:, None] + .5 + .5 * g) * d; ww = w[N // 2 + k][:, None] * (.5 - .5 * g) + w[N // 2 + k + 1][:, None] * (.5 + .5 * g)
        out['%d_%d' % (b, N)] = float(2 * (np.abs(h(x) - ww) @ wt).sum() * d)
b, N = 3, 2 ** 20; v = np.fromfile(R + 'exact_3/v_%d.bin' % N).reshape(2, -1)[0]; w = np.fromfile(R + 'exact_3/w_%d.bin' % N); s = 1 / (w.sum() * 2.0 / N); x = np.linspace(-1, 1, N + 1); cb = 1 / Beta(.5, b + 1); h = cb * (1 - x * x) ** b
hl = np.where(h > 0, h * np.log(np.where(h > 0, h, 1)), 0); mean = np.log(cb) + b * (digamma(b + 1) - digamma(b + 1.5)); e = -hl + h * mean; out['vdiff'] = float(np.abs(v * s - e).max()); json.dump(out, open(R + 'test_errors.json', 'w'), indent=1); print(out['vdiff'], np.abs(e).max())
