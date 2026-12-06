"""Readout presentation for a one-dimensional isotope tunneling model."""
import numpy as np

from McUtils.Data import UnitsData
from McUtils.Readouts import (
    Readout, ReadoutSection, ReadoutText, ReadoutTable, Column, TabularData, line_chart,
)


def tunneling_readout(results, potential, barrier, half_separation):
    """DVR results and potential are in atomic units; display energies in cm^-1."""
    to_cm = UnitsData.convert("Hartrees", "Wavenumbers")
    labels = list(results)
    energies = [result.wavefunctions.energies * to_cm for result in results.values()]
    splits = [e[1] - e[0] for e in energies]
    grid = next(iter(results.values())).grid
    density_curves = []
    for label, result in results.items():
        dx = result.grid[1] - result.grid[0]
        density = np.abs(result.wavefunctions.wavefunctions[:, 0]) ** 2 / dx
        density_curves.append(density)
    return Readout(
        ReadoutSection(
            ReadoutText("A symmetric quartic double well models a single proton-transfer coordinate. "
                        f"The barrier is {barrier * to_cm:.0f} cm⁻¹ and the minima lie at "
                        f"±{half_separation:g} bohr. Only the mass changes (1 and 2 u); the potential stays fixed. "
                        "These are illustrative effective masses, not a molecule-specific H/D prediction."),
            ReadoutTable(TabularData([
                Column("isotope", np.array(labels), label="Model"),
                Column("ground_energy", [e[0] for e in energies], label="E₀", unit="Wavenumbers", quantity="energy"),
                Column("first_energy", [e[1] for e in energies], label="E₁", unit="Wavenumbers", quantity="energy"),
                Column("splitting", splits, label="E₁ − E₀", unit="Wavenumbers", quantity="energy"),
            ], name="doublets")),
            ReadoutText(f"The heavier mass reduces the lowest doublet splitting by a factor of "
                        f"{splits[0] / splits[1]:.2f}. The splitting measures coupling between the wells; "
                        "a symmetric stationary ground state remains spread over both wells."),
            title="Mass controls tunneling", id="summary",
        ),
        ReadoutSection(
            line_chart(grid, potential(grid) * to_cm, x_label="Transfer coordinate", x_unit="BohrRadius",
                       x_quantity="length", y_label="Potential energy", y_unit="Wavenumbers", y_quantity="energy",
                       caption="Both isotope models use this same potential. Zero energy is at either minimum.",
                       id="potential", image_size=(680, 300), plot_range=([-1.3, 1.3], [0, 5000])),
            line_chart(grid, density_curves, names=labels, x_label="Transfer coordinate", x_unit="BohrRadius",
                       x_quantity="length", y_label="Probability density", y_unit="1/BohrRadius",
                       caption="DVR probabilities divided by the uniform grid spacing give a density normalized over q.",
                       id="density", image_size=(680, 300)),
            title="The barrier and the ground states", id="plots",
        ),
        ReadoutSection(
            ReadoutTable(TabularData([
                Column("state", np.arange(len(energies[0])), label="State"),
                *[Column(label, e, label=label, unit="Wavenumbers", quantity="energy")
                  for label, e in zip(labels, energies)],
            ], name="energies")),
            ReadoutText("This one-dimensional, fixed-potential model omits other vibrations, environmental asymmetry, and vibrationally adiabatic corrections."),
            title="Lowest six levels", id="levels",
        ),
        title="Isotope effects on proton-transfer tunneling",
        subtitle="Psience · CartesianDVR → doublet splittings and probability densities",
    )
