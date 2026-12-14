"""Every paper figure, its numbers and its legend, from the one recording list (paper_common.recordings).

    miniforge3\\python.exe -B make_all.py              rebuild the data and compute everything, then draw (about 20 min)
    miniforge3\\python.exe -B make_all.py figure       redraw from the saved results

Output in plots/paper/.  Order matters: bundle.py before figures 2-6, figure 4 before figure 5 (they share the movement-only control).
Figure 6 (encoding model) reads only the bundles and takes about 2 min.
"""
import os, sys, subprocess

STEPS = ['fig1_state.py', 'bundle.py', 'fig2_behaviour.py', 'fig3_axons.py', 'fig4_stimuli.py', 'fig5_events.py', 'fig6_model.py']
HERE = os.path.dirname(os.path.abspath(__file__))
redraw = sys.argv[1:] == ['figure']

for script in STEPS:
    if script == 'bundle.py' and redraw: continue
    args = ['force'] if script == 'bundle.py' else sys.argv[1:]
    print('==', script, *args, flush=True)
    subprocess.run([sys.executable, '-B', '-W', 'ignore::RuntimeWarning', os.path.join(HERE, script)] + args, check=True)
print('done')
