"""
DPD Simulations
===============

This example demonstrates how to set up and run a DPD simulation with slip-springs using pylimer-tools.

References: :cite:t:`langeloth_recovering_2013` and :cite:t:`schneider_simulation_2021`.

Assuming your ``pylimer_tools`` version was compiled with OpenMP,
to run this in parallel, you can use the typical OpenMP environment variables,
e.g., in the terminal before running your script: :code:`export OMP_NUM_THREADS=4` to use 4 threads.
"""

from pathlib import Path
import sys
import tempfile

import matplotlib.pyplot as plt
import pandas as pd

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)

from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools.io.read_lammps_output_file import read_data_file  # noqa: E402
from pylimer_tools_cpp import (  # noqa: E402
    AtomStyle,
    ComputedDoubleValues,
    ComputedIntValues,
    DPDSimulator,
    OutputConfiguration,
)

# Load a LAMMPS data file (replace with your file)
_fixtures_dir = find_fixtures_dir()
filePath = str(_fixtures_dir / "structure/melt_83_a_100.structure.out")
universe = read_data_file(
    filePath, atom_style=[AtomStyle.HYBRID, AtomStyle.BOND, AtomStyle.EDPD]
)

# Create the DPD simulator
dpd_simulator = DPDSimulator(
    universe=universe,
    seed="12345",  # Set a random seed for reproducibility*
)
# %%
# Note that the random seed does not guarantee the same results across different runs,
# as the DPD algorithm is inherently stochastic and will produce different results
# if you use more than one processor.

# Randomly sample slip-springs
dpd_simulator.create_slip_springs(num=100)

# Configure simulation outputs inside a temporary directory and run
with tempfile.TemporaryDirectory() as tmpdir:
    tmp_path = Path(tmpdir)
    step_output_path = tmp_path / "dpd_simulation_output.txt"
    avg_output_path = tmp_path / "dpd_simulation_avg_output.txt"

    step_output_config = OutputConfiguration()
    step_output_config.int_values = [
        ComputedIntValues.STEP,  # Output the simulation step
    ]
    step_output_config.double_values = [
        ComputedDoubleValues.TEMPERATURE,  # Output the temperature
        ComputedDoubleValues.PRESSURE,  # Output the pressure
        ComputedDoubleValues.STRESS_XX,  # Output the xx component of the stress tensor
        ComputedDoubleValues.STRESS_YY,  # Output the yy component of the stress tensor
        ComputedDoubleValues.STRESS_ZZ,  # Output the zz component of the stress tensor
    ]
    step_output_config.output_every = 10  # Output every 10 steps
    step_output_config.filename = str(step_output_path)
    dpd_simulator.config_step_output([step_output_config])

    # Configure what to average during the simulation
    avg_output_config = OutputConfiguration()
    avg_output_config.int_values = [
        ComputedIntValues.STEP,  # Output the simulation step
    ]
    avg_output_config.double_values = [
        ComputedDoubleValues.TEMPERATURE,  # Output the temperature
        ComputedDoubleValues.PRESSURE,  # Output the pressure
    ]
    avg_output_config.output_every = 10
    avg_output_config.use_every = 1
    avg_output_config.filename = str(avg_output_path)
    dpd_simulator.config_average_output([avg_output_config])

    dpd_simulator.run_simulation(
        n_steps=1000,  # Number of simulation steps
        dt=0.01,  # Time step size
        with_MC=True,  # Enable Monte Carlo moves of slip-springs
    )

    print("DPD simulation completed.")

    # %%
    # Read the output files and plot the diagonal stress components and
    # thermodynamic observables
    df = pd.read_csv(step_output_path, sep=r"\s+")
    avg_df = pd.read_csv(
        avg_output_path,
        sep=r"\s+",
        comment="#",
        names=["OutputStep", "Step", "Temperature", "Pressure"],
    )

fig, ax = plt.subplots(figsize=(7, 4.5))
for col, label in [
    ("Stress[0,0]", r"$\sigma_{xx}$"),
    ("Stress[1,1]", r"$\sigma_{yy}$"),
    ("Stress[2,2]", r"$\sigma_{zz}$"),
]:
    ax.plot(df["Step"], df[col], label=label)
ax.set_xlabel("Step")
ax.set_ylabel("Stress [DPD units]")
ax.set_title("Diagonal Stress Tensor Components")
ax.grid(True, linestyle="--", alpha=0.5)
ax.legend()
plt.tight_layout()
plt.show()

fig, (ax_temp, ax_press) = plt.subplots(2, 1, figsize=(7, 5.5), sharex=True)
ax_temp.plot(
    df["Step"], df["Temperature"], label="Instantaneous", color="#1f77b4", alpha=0.75
)
ax_temp.plot(
    avg_df["Step"],
    avg_df["Temperature"],
    label="Block average (10 steps)",
    color="#0b3c6d",
    linestyle="--",
)
ax_temp.set_ylabel("Temperature [DPD units]")
ax_temp.set_title("Temperature and Pressure")
ax_temp.grid(True, linestyle="--", alpha=0.5)
ax_temp.legend(loc="upper right")

ax_press.plot(
    df["Step"], df["Pressure"], label="Instantaneous", color="#d95f02", alpha=0.75
)
ax_press.plot(
    avg_df["Step"],
    avg_df["Pressure"],
    label="Block average (10 steps)",
    color="#7f3000",
    linestyle="--",
)
ax_press.set_xlabel("Step")
ax_press.set_ylabel("Pressure [DPD units]")
ax_press.grid(True, linestyle="--", alpha=0.5)
ax_press.legend(loc="upper right")

plt.tight_layout()
plt.show()
