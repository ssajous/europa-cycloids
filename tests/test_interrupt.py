"""A fit that runs in Rust must stop when the process gets an interrupt (Ctrl-C, or Interrupt in Jupyter).

The fit runs in a child process, so that the interrupt cannot end the test session.
"""
import subprocess
import sys
import textwrap
from pathlib import Path

SRC = Path(__file__).resolve().parent.parent / 'src'

# 25000 iterations take about four seconds when nothing stops them
SCRIPT = textwrap.dedent('''
    import os
    import signal
    import sys
    import threading
    import time
    import warnings

    warnings.simplefilter('ignore')
    sys.path.insert(0, os.getcwd())

    import backend
    import cycloidData
    import fitting
    import utils

    backend.set_backend('rust')
    interior = utils.import_interior('interior1')
    curve = cycloidData.load_all_cycloids()['alex'].curve
    constraints = [dict(minValue=0, maxValue=1, wrapValue=True), dict(minValue=0, maxValue=1)]

    threading.Timer(0.3, os.kill, (os.getpid(), signal.SIGINT)).start()
    start = time.perf_counter()
    try:
        fitting.Adam(alpha=0.05, decay=0.05).minimize(
            fitting.test_stress_parameters, curve, [0.4, 0.67], interior, constraints=constraints, batch_size=16,
            max_iterations=25000, patience=None, info_frequency=10 ** 9, seed=1)
        outcome = 'finished'
    except KeyboardInterrupt:
        outcome = 'interrupted'

    print(outcome, time.perf_counter() - start)
''')


def test_interrupt_stops_a_running_fit():
    result = subprocess.run([sys.executable, '-c', SCRIPT], cwd=SRC, capture_output=True, text=True, timeout=120)

    assert result.returncode == 0, result.stderr
    outcome, seconds = result.stdout.split()[-2:]
    assert outcome == 'interrupted'
    # The interrupt is sent after 0.3 s and the fit looks for one every 50 ms
    assert float(seconds) < 1.5
