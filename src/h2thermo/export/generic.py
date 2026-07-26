"""Export a ThermoTable to CSV and JSON, for tools other than pyCycle.

Unlike :func:`~h2thermo.export.pycycle.write_pycycle_table`, these adapters
target no specific consumer's schema. There is no external format to match
measurements against, so the choices here are h2thermo's own:

* CSV is one row per grid node (a "tidy" or "long" table), the layout
  spreadsheet tools and ``pandas.read_csv`` expect without configuration.
  Column headers carry explicit units (``enthalpy_J_per_kg``, not
  ``enthalpy``), because a CSV file has no separate channel for that
  information and a unit mismatch on read is a silent, expensive mistake.
* JSON preserves the grid's array structure instead of flattening it, and
  carries ``table.metadata`` and an explicit ``units`` block alongside the
  data. Property keys match :data:`~h2thermo.table.PROPERTY_NAMES` exactly
  (``enthalpy``, not ``enthalpy_J_per_kg``); the units live once, in the
  ``units`` block, rather than being repeated into every key name.

Both include every grid node, including any where the equilibrium solver
did not converge (stored as ``null`` in JSON, empty in CSV). This is a
deliberate difference from :func:`~h2thermo.export.pycycle.write_pycycle_table`,
which refuses an incomplete grid: pyCycle's structured metamodel requires
every cell filled, but a CSV or JSON reader can simply skip missing rows,
so there is no reason to make these two adapters fail where pyCycle's must.
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np

from h2thermo.table import PROPERTY_NAMES, ThermoTable

__all__ = [
    "PROPERTY_UNITS",
    "write_csv_table",
    "write_json_table",
]

#: Unit of each entry in :data:`~h2thermo.table.PROPERTY_NAMES`, used to
#: build self-describing CSV column headers and the JSON ``units`` block.
PROPERTY_UNITS: dict[str, str] = {
    "enthalpy": "J/kg",
    "entropy": "J/(kg*K)",
    "cp": "J/(kg*K)",
    "cv": "J/(kg*K)",
    "gamma": "dimensionless",
    "cp_equilibrium": "J/(kg*K)",
    "cv_equilibrium": "J/(kg*K)",
    "isentropic_exponent": "dimensionless",
    "mean_molecular_weight": "kg/kmol",
    "density": "kg/m^3",
}


def _csv_field_name(property_name: str) -> str:
    """The CSV column header for a property, with its unit appended."""
    unit = (
        PROPERTY_UNITS[property_name]
        .replace("/", "_per_")
        .replace("(", "")
        .replace(")", "")
        .replace("*", "")
        .replace("^", "")
    )
    return f"{property_name}_{unit}"


def write_csv_table(
    table: ThermoTable, path: str | Path, include_mole_fractions: bool = True
) -> Path:
    """Write ``table`` as a tidy CSV, one row per grid node.

    Parameters
    ----------
    table : ThermoTable
        Table to export.
    path : str or pathlib.Path
        Destination file. The ``.csv`` suffix is appended when absent.
    include_mole_fractions : bool, optional
        Whether to add one column per species (``x_<species>``). Doubles
        roughly the column count for the default hydrogen mechanism; disable
        for a smaller file when only the bulk properties are needed.

    Returns
    -------
    pathlib.Path
        The path actually written.

    Notes
    -----
    Nodes at which the equilibrium solver did not converge are written with
    empty fields rather than omitted, so that row count always equals
    ``table.grid.size`` and a reader can distinguish "not computed" from
    "computed as zero".
    """
    path = Path(path)
    if path.suffix != ".csv":
        path = path.with_suffix(".csv")
    path.parent.mkdir(parents=True, exist_ok=True)

    fieldnames = ["temperature_K", "pressure_Pa", "equivalence_ratio"]
    fieldnames += [_csv_field_name(name) for name in PROPERTY_NAMES]
    if include_mole_fractions:
        fieldnames += [f"x_{species}" for species in table.species_names]

    temperature = table.grid.temperature
    pressure = table.grid.pressure
    equivalence_ratio = table.grid.equivalence_ratio

    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(fieldnames)

        for i, t_value in enumerate(temperature):
            for j, p_value in enumerate(pressure):
                for k, phi_value in enumerate(equivalence_ratio):
                    row = [t_value, p_value, phi_value]
                    for name in PROPERTY_NAMES:
                        value = table.properties[name][i, j, k]
                        row.append("" if math.isnan(value) else value)
                    if include_mole_fractions:
                        for species_index in range(len(table.species_names)):
                            value = table.mole_fractions[i, j, k, species_index]
                            row.append("" if math.isnan(value) else value)
                    writer.writerow(row)

    return path


def _nan_safe(array: np.ndarray) -> list:
    """Recursively convert a NumPy array to nested lists, NaN to ``None``.

    Plain ``ndarray.tolist()`` turns NaN into the float ``nan``, which
    Python's ``json`` module then writes as the bare token ``NaN`` -- valid
    for ``json.loads`` to read back, but not valid JSON by the RFC 8259
    grammar, and rejected by stricter parsers in other languages. ``None``
    serialises to ``null``, which every JSON parser accepts.
    """
    if array.ndim == 0:
        value = float(array)
        return None if math.isnan(value) else value
    return [_nan_safe(array[index]) for index in range(array.shape[0])]


def write_json_table(
    table: ThermoTable, path: str | Path, include_mole_fractions: bool = True
) -> Path:
    """Write ``table`` as JSON, preserving its grid structure.

    Parameters
    ----------
    table : ThermoTable
        Table to export.
    path : str or pathlib.Path
        Destination file. The ``.json`` suffix is appended when absent.
    include_mole_fractions : bool, optional
        Whether to include the full ``[T, P, phi, species]`` mole-fraction
        array. This is the largest single field for a mechanism with many
        species; disable it for a smaller file when only the bulk
        properties are needed.

    Returns
    -------
    pathlib.Path
        The path actually written.

    Notes
    -----
    Non-convergent nodes are written as ``null``; see :func:`_nan_safe`.
    """
    path = Path(path)
    if path.suffix != ".json":
        path = path.with_suffix(".json")
    path.parent.mkdir(parents=True, exist_ok=True)

    payload = {
        "format": "h2thermo-json-v1",
        "metadata": table.metadata,
        "grid": {
            "temperature_K": table.grid.temperature.tolist(),
            "pressure_Pa": table.grid.pressure.tolist(),
            "equivalence_ratio": table.grid.equivalence_ratio.tolist(),
        },
        "units": PROPERTY_UNITS,
        "properties": {
            name: _nan_safe(table.properties[name]) for name in PROPERTY_NAMES
        },
    }
    if include_mole_fractions:
        payload["species_names"] = list(table.species_names)
        payload["mole_fractions"] = _nan_safe(table.mole_fractions)

    with path.open("w") as handle:
        json.dump(payload, handle, indent=2)

    return path
