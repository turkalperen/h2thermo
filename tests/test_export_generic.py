"""Tests for the CSV and JSON export adapters.

Unlike ``test_export_pycycle.py``, there is no external tool's schema to
check against here: CSV and JSON are h2thermo's own layout, so these tests
check internal consistency (row counts, shapes, round-tripping) and the
NaN-handling behaviour documented in the module docstring, rather than
compatibility with a third party.
"""

import copy
import csv
import json

import numpy as np
import pytest

from h2thermo.export.generic import PROPERTY_UNITS, write_csv_table, write_json_table
from h2thermo.table import PROPERTY_NAMES, GridSpecification, ThermoTable

TEST_SHAPE = (3, 2, 2)


@pytest.fixture(scope="module")
def table() -> ThermoTable:
    """A small table; content is not the point of these tests, shape is."""
    grid = GridSpecification.linear(
        temperature_range=(500.0, 2000.0),
        pressure_range=(1.0e5, 10.0e5),
        equivalence_ratio_range=(0.2, 1.0),
        shape=TEST_SHAPE,
    )
    return ThermoTable.generate(grid)


@pytest.fixture
def table_with_failed_node(table) -> ThermoTable:
    """A copy of ``table`` with one node marked non-convergent (NaN)."""
    broken = copy.deepcopy(table)
    broken.properties["cp"][0, 0, 0] = np.nan
    broken.properties["enthalpy"][0, 0, 0] = np.nan
    broken.mole_fractions[0, 0, 0, 0] = np.nan
    return broken


class TestPropertyUnits:
    """The units block used to build CSV headers and the JSON units field."""

    def test_every_property_has_a_unit(self):
        assert set(PROPERTY_UNITS) == set(PROPERTY_NAMES)


class TestWriteCsvTable:
    """Row and column content of the written CSV file."""

    def test_appends_the_expected_suffix(self, table, tmp_path):
        written = write_csv_table(table, tmp_path / "table_without_suffix")
        assert written.suffix == ".csv"
        assert written.exists()

    def test_row_count_equals_grid_size(self, table, tmp_path):
        path = write_csv_table(table, tmp_path / "table.csv")
        with path.open() as handle:
            rows = list(csv.reader(handle))
        assert len(rows) - 1 == table.grid.size  # minus the header row

    def test_columns_include_every_property_and_species_by_default(
        self, table, tmp_path
    ):
        path = write_csv_table(table, tmp_path / "table.csv")
        with path.open() as handle:
            header = next(csv.reader(handle))

        assert {"temperature_K", "pressure_Pa", "equivalence_ratio"} <= set(header)
        for name in PROPERTY_NAMES:
            assert any(column.startswith(name) for column in header), name
        for species in table.species_names:
            assert f"x_{species}" in header

    def test_mole_fractions_can_be_omitted(self, table, tmp_path):
        path = write_csv_table(
            table, tmp_path / "table.csv", include_mole_fractions=False
        )
        with path.open() as handle:
            header = next(csv.reader(handle))

        assert not any(column.startswith("x_") for column in header)

    def test_a_healthy_node_round_trips_to_the_stored_value(self, table, tmp_path):
        path = write_csv_table(table, tmp_path / "table.csv")
        with path.open() as handle:
            first_row = next(csv.DictReader(handle))

        assert float(first_row["temperature_K"]) == table.grid.temperature[0]
        assert float(first_row["enthalpy_J_per_kg"]) == pytest.approx(
            table.properties["enthalpy"][0, 0, 0]
        )

    def test_non_convergent_node_is_written_as_an_empty_field(
        self, table_with_failed_node, tmp_path
    ):
        path = write_csv_table(table_with_failed_node, tmp_path / "table.csv")
        with path.open() as handle:
            first_row = next(csv.DictReader(handle))

        assert first_row["enthalpy_J_per_kg"] == ""
        assert first_row["cp_J_per_kgK"] == ""
        # A healthy property at the same node is unaffected.
        assert first_row["entropy_J_per_kgK"] != ""


class TestWriteJsonTable:
    """Structure and content of the written JSON file."""

    def test_appends_the_expected_suffix(self, table, tmp_path):
        written = write_json_table(table, tmp_path / "table_without_suffix")
        assert written.suffix == ".json"
        assert written.exists()

    def test_grid_axes_match_the_table(self, table, tmp_path):
        path = write_json_table(table, tmp_path / "table.json")
        with path.open() as handle:
            payload = json.load(handle)

        assert payload["grid"]["temperature_K"] == table.grid.temperature.tolist()
        assert payload["grid"]["pressure_Pa"] == table.grid.pressure.tolist()
        assert (
            payload["grid"]["equivalence_ratio"]
            == table.grid.equivalence_ratio.tolist()
        )

    def test_metadata_is_carried_through_unchanged(self, table, tmp_path):
        path = write_json_table(table, tmp_path / "table.json")
        with path.open() as handle:
            payload = json.load(handle)

        assert payload["metadata"] == table.metadata

    def test_property_arrays_have_the_grid_shape(self, table, tmp_path):
        path = write_json_table(table, tmp_path / "table.json")
        with path.open() as handle:
            payload = json.load(handle)

        n_t, n_p, n_phi = table.grid.shape
        for name in PROPERTY_NAMES:
            array = np.array(payload["properties"][name])
            assert array.shape == (n_t, n_p, n_phi)

    def test_a_healthy_node_round_trips_to_the_stored_value(self, table, tmp_path):
        path = write_json_table(table, tmp_path / "table.json")
        with path.open() as handle:
            payload = json.load(handle)

        assert payload["properties"]["enthalpy"][0][0][0] == pytest.approx(
            table.properties["enthalpy"][0, 0, 0]
        )

    def test_mole_fractions_have_the_grid_plus_species_shape_by_default(
        self, table, tmp_path
    ):
        path = write_json_table(table, tmp_path / "table.json")
        with path.open() as handle:
            payload = json.load(handle)

        n_t, n_p, n_phi = table.grid.shape
        n_species = len(table.species_names)
        array = np.array(payload["mole_fractions"])
        assert array.shape == (n_t, n_p, n_phi, n_species)
        assert payload["species_names"] == list(table.species_names)

    def test_mole_fractions_can_be_omitted(self, table, tmp_path):
        path = write_json_table(
            table, tmp_path / "table.json", include_mole_fractions=False
        )
        with path.open() as handle:
            payload = json.load(handle)

        assert "mole_fractions" not in payload
        assert "species_names" not in payload

    def test_non_convergent_node_is_written_as_null_not_the_string_nan(
        self, table_with_failed_node, tmp_path
    ):
        path = write_json_table(table_with_failed_node, tmp_path / "table.json")

        # A bare NaN token, as Python's json module would emit by default
        # for a float NaN, is not valid per the JSON grammar (RFC 8259).
        # Guard against ever regressing to that by checking the raw text.
        raw_text = path.read_text()
        assert "NaN" not in raw_text

        with path.open() as handle:
            payload = json.load(handle)
        assert payload["properties"]["enthalpy"][0][0][0] is None
        assert payload["properties"]["cp"][0][0][0] is None
        assert payload["mole_fractions"][0][0][0][0] is None
        # A healthy property at the same node is unaffected.
        assert payload["properties"]["entropy"][0][0][0] is not None
