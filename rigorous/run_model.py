"""Runs the certified computation for one map in the folder runs/<name>:
   python3 run_model.py name model.json p0 eta log2(N_c) n_max log2(N) [parts]
   parts: any of v (shape), l (Lasota-Yorke), u (coarse operator), f (density), o (integrals), a (assembly), x (covariance), y (its assembly);
   default vlufoa.  Environment: THREADS."""
import os, subprocess, sys, time, pathlib, json
name, model, p0, eta, lnc, nmax, ln = sys.argv[1:8]; parts = sys.argv[8] if len(sys.argv) > 8 else 'vlufoa'
here = pathlib.Path(__file__).resolve().parent; run = here.parent/'runs'/name; run.mkdir(parents=True, exist_ok=True); (run/'logs').mkdir(exist_ok=True)
env = dict(os.environ, MODEL=str((here.parent/'model'/model).resolve()), OMP_NUM_THREADS=os.environ.get('THREADS', '2')); B = here/'bin'
cmds = {'v': [B/'verify'], 'l': [B/'ly', p0, eta], 'u': [B/'ulamc', lnc, nmax], 'f': [B/'fine', ln], 'o': [B/'obs', ln, '1e-10'],
        'a': [sys.executable, here/'assemble.py', 'ly_%s_%s.txt' % (p0, eta), 'decay_%d.txt' % 2 ** int(lnc), 'fine_%d.txt' % 2 ** int(ln), 'obs_%d.txt' % 2 ** int(ln)]}
def variance_args():          # LT, NT: ratios of the computed integrals, so that int X~ w and int Y~ w are nearly 0
    o = {l.split()[0]: float(l.split()[1]) for l in open(run/('obs_%d.txt' % 2 ** int(ln)))}; w0 = [float(l.split()[1]) for l in open(run/('fine_%d.txt' % 2 ** int(ln))) if l.startswith('supw')][0]
    whole = lambda k, S: (o[k+'_lo']+o[k+'_hi'])/2+2*w0*o[S]          # the part near 0 included (the density is largest at 0)
    return [B/'var', ln, '%.17g' % (whole('logFp', 'S1')/whole('r', 'S2')), '%.17g' % (whole('Z', 'S3')/whole('r', 'S2')), '0', '0']
for c in parts:
    if c == 'x': cmds['x'] = variance_args()
    if c == 'y': cmds['y'] = [sys.executable, here/'assemble_var.py', 'ly_%s_%s.txt' % (p0, eta), 'certified_%d_%d.json' % (2 ** int(lnc), 2 ** int(ln)), 'var_%d.txt' % 2 ** int(ln), 'flow']
    t = time.time(); r = subprocess.run([str(x) for x in cmds[c]], cwd=run, env=env, capture_output=True, text=True); open(run/'logs'/(c + '.log'), 'w').write(r.stdout + r.stderr)
    print(name, c, 'exit', r.returncode, '%.0f s' % (time.time() - t), '[2^%s]' % ln, (r.stdout.strip().split('\n') or [''])[-1][:150], flush=True)
    if r.returncode: print(r.stderr[-300:]); sys.exit(1)
