"""Validate an h2thermo-exported table inside a live pyCycle engine model.

``test_export_pycycle.py`` checks only that :func:`write_pycycle_table`
produces the schema pyCycle expects; pyCycle itself is not installed for
that test. This module goes further: it builds and runs an actual
OpenMDAO/pyCycle model (flight conditions, inlet, compressor and combustor)
driven entirely by an h2thermo-generated table, then cross-checks the
result against an independent Cantera equilibrium solve that reproduces
pyCycle's own energy-balance convention. See docs/validation.md section 7
for the full write-up and measured numbers.

pyCycle and a numpy version below 2.4 are required and are not part of the
base development environment; install them with ``pip install -e ".[pycycle]"``.
numpy 2.4 turns a deprecated scalar-array coercion that pyCycle 4.4.0's
tabular combustor relies on into a hard error -- a pyCycle-side
incompatibility, not an h2thermo one. Tests in this module are skipped
automatically when pyCycle is not installed.
"""

from __future__ import annotations

import pickle

import numpy as np
import pytest

pycycle = pytest.importorskip(
    "pycycle", reason='optional pyCycle integration test; install with .[pycycle]'
)

import cantera as ct  # noqa: E402
import openmdao.api as om  # noqa: E402
import pycycle.api as pyc  # noqa: E402

from h2thermo.equilibrium import (  # noqa: E402
    DEFAULT_FUEL,
    DEFAULT_MECHANISM,
    DRY_AIR,
    create_gas,
)
from h2thermo.export.pycycle import (  # noqa: E402
    stoichiometric_fuel_air_ratio,
    write_pycycle_table,
)
from h2thermo.table import GridSpecification, ThermoTable  # noqa: E402

#: Design-point conditions for the minimal cycle. Chosen to be a plausible
#: operating point (moderate pressure ratio, fuel-lean combustion) rather
#: than a specific engine's actual design.
DESIGN_FUEL_AIR_RATIO = 0.02
DESIGN_PRESSURE_RATIO = 10.0
DESIGN_COMPRESSOR_EFFICIENCY = 0.85
DESIGN_MASS_FLOW = 10.0  # lbm/s
COMBUSTOR_PRESSURE_LOSS = 0.03
FUEL_REFERENCE_TEMPERATURE = 298.15  # K; matches pyCycle's mix:h = 0 default

#: Relative tolerance for the pyCycle-vs-Cantera cross-check. The measured
#: agreement is closer to 0.01%; this leaves headroom for grid coarseness.
CROSS_CHECK_TOLERANCE = 1.0e-3


class _MiniCycle(pyc.Cycle):
    """Flight conditions -> inlet -> compressor -> combustor, TABULAR mode.

    Deliberately minimal: this exists to prove the exported table drives a
    converged, physically sensible engine model, not to model a specific
    engine. A turbine and nozzle would add aero-performance complexity
    without exercising more of h2thermo's thermodynamic data.
    """

    def initialize(self):
        self.options.declare("table_spec", desc="pyCycle tabular thermo spec")
        super().initialize()

    def setup(self):
        self.options["thermo_method"] = "TABULAR"
        self.options["thermo_data"] = self.options["table_spec"]

        self.add_subsystem("fc", pyc.FlightConditions())
        self.add_subsystem("inlet", pyc.Inlet())
        self.add_subsystem(
            "comp",
            pyc.Compressor(map_data=pyc.AXI5, map_extrap=True),
            promotes_inputs=["Nmech"],
        )
        self.add_subsystem("burner", pyc.Combustor(fuel_type="FAR"))

        self.pyc_connect_flow("fc.Fl_O", "inlet.Fl_I", connect_w=False)
        self.pyc_connect_flow("inlet.Fl_O", "comp.Fl_I")
        self.pyc_connect_flow("comp.Fl_O", "burner.Fl_I")

        newton = self.nonlinear_solver = om.NewtonSolver(solve_subsystems=True)
        newton.options["atol"] = 1.0e-8
        newton.options["rtol"] = 1.0e-8
        newton.options["maxiter"] = 25
        self.linear_solver = om.DirectSolver()

        super().setup()


@pytest.fixture(scope="module")
def table_spec(tmp_path_factory: pytest.TempPathFactory) -> dict:
    """An H2-air pyCycle table spec, including the pure-air row."""
    grid = GridSpecification(
        temperature=np.linspace(250.0, 3000.0, 24),
        pressure=np.geomspace(2.0e4, 60.0e5, 14),
        equivalence_ratio=np.concatenate([[0.0], np.linspace(0.2, 1.0, 9)]),
    )
    table = ThermoTable.generate(grid)
    assert table.failed_node_count == 0

    path = tmp_path_factory.mktemp("pycycle") / "h2_air.pkl"
    write_pycycle_table(table, path)
    with open(path, "rb") as handle:
        return pickle.load(handle)


@pytest.fixture(scope="module")
def converged_problem(table_spec: dict) -> om.Problem:
    """A design-point problem built from ``_MiniCycle`` and run to convergence."""
    prob = om.Problem()
    prob.model = _MiniCycle(table_spec=table_spec)
    prob.model.set_input_defaults(
        "inlet.Fl_I:stat:W", DESIGN_MASS_FLOW, units="lbm/s"
    )
    prob.model.set_input_defaults("Nmech", 8000.0, units="rpm")
    prob.setup(check=False)

    prob.set_val("fc.alt", 0, units="ft")
    prob.set_val("fc.MN", 1.0e-6)
    prob.set_val("inlet.MN", 0.6)
    prob.set_val("comp.MN", 0.3)
    prob.set_val("burner.MN", 0.3)
    prob.set_val("comp.PR", DESIGN_PRESSURE_RATIO)
    prob.set_val("comp.eff", DESIGN_COMPRESSOR_EFFICIENCY)
    prob.set_val("burner.Fl_I:FAR", DESIGN_FUEL_AIR_RATIO)
    prob.set_val("burner.dPqP", COMBUSTOR_PRESSURE_LOSS)

    prob.set_solver_print(level=-1)
    prob.run_model()
    return prob


def test_cycle_converges_to_a_physical_state(converged_problem: om.Problem) -> None:
    """Each stage raises temperature, and the fuel flow matches the set FAR."""
    inlet_temperature = converged_problem.get_val("inlet.Fl_O:tot:T", units="degK")[0]
    compressor_exit_temperature = converged_problem.get_val(
        "comp.Fl_O:tot:T", units="degK"
    )[0]
    combustor_exit_temperature = converged_problem.get_val(
        "burner.Fl_O:tot:T", units="degK"
    )[0]

    assert compressor_exit_temperature > inlet_temperature
    assert combustor_exit_temperature > compressor_exit_temperature

    fuel_flow = converged_problem.get_val("burner.Wfuel", units="lbm/s")[0]
    assert fuel_flow == pytest.approx(
        DESIGN_FUEL_AIR_RATIO * DESIGN_MASS_FLOW, rel=1.0e-6
    )


def test_combustor_exit_matches_independent_cantera_solve(
    converged_problem: om.Problem,
) -> None:
    """Cross-check pyCycle's tabular combustor against a direct Cantera solve.

    pyCycle's TABULAR combustor never calls Cantera: it mass-averages the
    incoming air enthalpy with the fuel's enthalpy at the table's reference
    state (``mix:h = 0``) and looks up the resulting temperature against
    the exported table's ``h(T, P, FAR)`` surface. This test reconstructs
    that same energy balance directly in Cantera, at the compressor's
    actual exit temperature, and equilibrates it independently.
    """
    compressor_exit_temperature = converged_problem.get_val(
        "comp.Fl_O:tot:T", units="degK"
    )[0]
    combustor_exit_pressure = converged_problem.get_val(
        "burner.Fl_O:tot:P", units="Pa"
    )[0]
    tabular_exit_temperature = converged_problem.get_val(
        "burner.Fl_O:tot:T", units="degK"
    )[0]

    hot_air = create_gas(DEFAULT_MECHANISM)
    hot_air.TPX = compressor_exit_temperature, ct.one_atm, DRY_AIR
    air_enthalpy = hot_air.enthalpy_mass

    reference_fuel = create_gas(DEFAULT_MECHANISM)
    reference_fuel.TPX = FUEL_REFERENCE_TEMPERATURE, ct.one_atm, {DEFAULT_FUEL: 1.0}
    fuel_enthalpy = reference_fuel.enthalpy_mass

    mixed_enthalpy = (
        air_enthalpy + DESIGN_FUEL_AIR_RATIO * fuel_enthalpy
    ) / (1.0 + DESIGN_FUEL_AIR_RATIO)
    equivalence_ratio = DESIGN_FUEL_AIR_RATIO / stoichiometric_fuel_air_ratio()

    equilibrium_mixture = create_gas(DEFAULT_MECHANISM)
    equilibrium_mixture.set_equivalence_ratio(
        equivalence_ratio, DEFAULT_FUEL, dict(DRY_AIR)
    )
    equilibrium_mixture.HP = mixed_enthalpy, combustor_exit_pressure
    equilibrium_mixture.equilibrate("HP")

    relative_difference = abs(
        equilibrium_mixture.T - tabular_exit_temperature
    ) / equilibrium_mixture.T
    assert relative_difference < CROSS_CHECK_TOLERANCE
