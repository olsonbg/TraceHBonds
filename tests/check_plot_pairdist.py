"""Check the optional PairDist plotter without a display or external data."""
from pathlib import Path
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from plot_pairdist import plot_runs, read_run


with tempfile.TemporaryDirectory() as folder:
    path = Path(folder) / "sample.csv"
    header = "# r R(r) g(r) G(r) R_intra g_intra G_intra R_inter g_inter G_inter\n"
    table = header + "0.1 20 3 30 50 1 60 80 2 90\n0.3 21 7 31 51 4 61 81 3 91\n"
    path.write_text("# Mean of 1 frame\n" + table + "# Types 1 1\n" + table)
    data = read_run(path)
    np.testing.assert_allclose(data, [[0.1, 0.3], [3, 7], [1, 4], [2, 3]])
    for invalid in (table + table, table + "# Types 1 1\n" + table + "# Frame 2 timestep 8\n" + table,
                    "0.1 1 2 3\n"):
        path.write_text(invalid)
        try:
            read_run(path)
        except ValueError:
            pass
        else:
            raise AssertionError("accepted multiple frames or missing components")

for n in (1, 2, 3):
    runs = [data * k for k in range(1, n + 1)]
    fig = plot_runs(runs, list("ABC")[:n])
    fig.canvas.draw()
    assert len(fig.axes) == (1 if n == 1 else 3)
    for k, ax in enumerate(fig.axes):
        assert all(spine.get_visible() for spine in ax.spines.values())
        for axis in (ax.xaxis, ax.yaxis):
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                assert tick.get_tickdir() == "in"
                assert tick.tick1line.get_visible() and tick.tick2line.get_visible()
        assert len(ax.lines) == (2 if n == 1 else n)
        for i, line in enumerate(ax.lines):
            assert line.get_linestyle() == "-"
            run = runs[0] if n == 1 else runs[i]
            np.testing.assert_array_equal(line.get_xdata(), run[0])
            np.testing.assert_array_equal(line.get_ydata(), run[i + 2 if n == 1 else k + 1])
    plt.close(fig)
print("PairDist plot checks passed for one, two and three runs")
