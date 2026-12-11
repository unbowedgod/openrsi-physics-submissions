"""Replay chosen bnb2 slices from scratch, from a separate folder, with the exact argv/env of the
original log; checkpoint every 600 s (HEPT_CKPT) and resume from it (HEPT_RESUME) if a previous part stopped.
Usage: python -I replay_driver.py <release_root> <out_dir> <mode:k> [<mode:k> ...]"""
import sys, os, json, subprocess, time
rel, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]); jobs = sys.argv[3:]
os.makedirs(out, exist_ok=True)
py = sys.executable
for job in jobs:
    mode, k = job.split(':')
    src = os.path.join(rel, 'runs', 'sweep_main_a1' if mode == 'main' else 'sweep_obt_a1', f'k{k}.log')
    lines = open(src, encoding='utf-8').read().splitlines()
    argv = json.loads([l for l in lines if l.startswith('argv ')][0][5:])
    env0 = dict(l[4:].split(' = ', 1) for l in lines if l.startswith('env '))
    ckpt = os.path.join(out, f'ckpt_{mode}_k{k}.npy')
    parts = sorted(f for f in os.listdir(out) if f.startswith(f'{mode}_k{k}.') and f.endswith('.log'))
    if any('"done": true' in open(os.path.join(out, f), encoding='utf-8').read() for f in parts):
        print('skip', job, flush=True); continue
    logp = os.path.join(out, f'{mode}_k{k}.part{len(parts)}.log')
    resume = len(parts) > 0 and os.path.exists(ckpt)
    env = {k_: v for k_, v in os.environ.items() if not k_.startswith('HEPT_')}
    env.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    for k_, v in env0.items():
        if k_ in ('HEPT_CKPT', 'HEPT_CKPT_EVERY', 'HEPT_RESUME'): continue
        if k_ == 'HEPT_CHARTS': v = os.path.join(rel, v)
        if k_ == 'HEPT_OBT4': v = ','.join(os.path.join(rel, p) for p in v.split(','))
        env[k_] = v
    env['HEPT_CKPT'] = ckpt; env['HEPT_CKPT_EVERY'] = '600'
    if resume: env['HEPT_RESUME'] = ckpt
    args = list(argv)
    args[0] = os.path.join(rel, args[0])        # f_w030.npy (dl_ref.json is read beside it)
    args[4] = '100000'                          # wall-time limit (s); never binding here
    args = args[:6]                             # no dump file
    cmd = [py, '-I', os.path.join(rel, 'src', 'bnb2.py')] + args
    t = time.time()
    with open(logp, 'w', encoding='utf-8') as fo:
        fo.write(f'replay of {os.path.relpath(src, rel)} started {time.strftime("%Y-%m-%d %H:%M:%S")} local\n'); fo.flush()
        subprocess.run(cmd, env=env, stdout=fo, stderr=subprocess.STDOUT, cwd=out)
    print(job, 'finished in', round(time.time() - t), 's', flush=True)
