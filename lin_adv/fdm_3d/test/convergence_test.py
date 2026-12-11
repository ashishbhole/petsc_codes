import os
import sys
import subprocess
import numpy as np
from matplotlib import pyplot as plt

# run from the directory containing this script (param.in is read from cwd)
script_dir = os.path.dirname(os.path.abspath(__file__))
os.chdir(script_dir)

# path to executable
exe = os.path.join(script_dir, '..', 'src', 'exe')
if not os.path.isfile(exe):
    sys.exit("Could not find " + exe + " (build it with make in ../src)")

# make sure the PETSc shared library can be found at runtime
env = os.environ.copy()
petsc_dir = env.get('PETSC_DIR')
if petsc_dir:
    libdir = os.path.join(petsc_dir, 'lib')
    env['LD_LIBRARY_PATH'] = libdir + os.pathsep + env.get('LD_LIBRARY_PATH', '')

# no of points in each direction (3D: N^3 points in total, so keep these moderate)
lc = [20, 40, 80, 100]
rows = []
for n in lc:
    print('Running with Np = ' + str(n))
    # -itsave: do not write solution files during the convergence runs (large in 3D)
    cmd = [exe, '-da_grid_x', str(n), '-da_grid_y', str(n), '-da_grid_z', str(n),
           '-ts_type', 'rk', '-ts_rk_type', '4', '-itsave', '100000000']
    res = subprocess.run(cmd, env=env, capture_output=True, text=True)
    with open('out_' + str(n), 'w') as f:
        f.write(res.stdout + res.stderr)
    if res.returncode != 0:
        sys.exit('Run with Np = %d failed (exit code %d):\n%s'
                 % (n, res.returncode, (res.stdout + res.stderr)[-2000:]))
    lines = [l for l in res.stdout.splitlines() if l.strip()]
    try:
        dx, err = map(float, lines[-1].replace('D', 'E').split()[:2])
    except (IndexError, ValueError):
        sys.exit('Could not parse "dx error" from last line of output for Np = %d:\n%s'
                 % (n, lines[-1] if lines else '<no output>'))
    print('   dx = %e   L2 error = %e' % (dx, err))
    rows.append((dx, err))

data = np.array(rows)
np.savetxt('error.dat', data)

dx = data[:, 0]
err_l2 = data[:, 1]

# observed order of convergence between successive grids
for i in range(1, len(dx)):
    p = np.log(err_l2[i] / err_l2[i-1]) / np.log(dx[i] / dx[i-1])
    print('order (%g -> %g): %.3f' % (dx[i-1], dx[i], p))

plt.autoscale(tight=False)
plt.loglog(dx, err_l2, 'o-', linewidth=2)
plt.loglog(dx, dx, '--', linewidth=2)
plt.loglog(dx, dx**2, '--', linewidth=2)
plt.loglog(dx, dx**3, '--', linewidth=2)
plt.loglog(dx, dx**4, '--', linewidth=2)
plt.xlabel('dx')
plt.ylabel('Error')
plt.legend(('L2', '1st', '2nd', '3rd', '4th'))
plt.savefig('error.pdf')
plt.show()
