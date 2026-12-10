import importlib.util
import sys
from types import ModuleType, SimpleNamespace
from unittest.mock import Mock

import h5py
import numpy as np
import pytest
from obspy import UTCDateTime

from seismic_waveform_factory import simulation


@pytest.fixture
def axitra_backend(monkeypatch):
    # Axitra and its executable are optional. Substitute the external wrapper
    # while loading the adapter, leaving the adapter's own code under test.
    external = ModuleType("axitra")
    external.Axitra = Mock()
    external.moment = SimpleNamespace(green=Mock(), conv=Mock())
    spec = importlib.util.find_spec(f"{simulation.__name__}.axitra")
    adapter = importlib.util.module_from_spec(spec)
    with monkeypatch.context() as patch:
        patch.setitem(sys.modules, "axitra", external)
        spec.loader.exec_module(adapter)
    return adapter, external


def test_axitra_source_coordinates_and_moment(axitra_backend, point_source_file):
    adapter, _ = axitra_backend

    coordinates, history, dt, rates = adapter.create_axitra_source_from_h5(
        point_source_file
    )

    np.testing.assert_array_equal(coordinates, [[1, 45, 12, 1500]])
    assert history[0, 0] == 1
    assert history[0, 1] == pytest.approx(2e15)
    np.testing.assert_array_equal(history[0, -3:], [0, 0, 0])
    assert dt == 0.5
    np.testing.assert_array_equal(rates, [[0, 1, 1, 0]])

    with h5py.File(point_source_file, "r+") as data:
        data.attrs["coordinates_convention"] = "projected"
    with pytest.raises(AssertionError, match="Expected coordinates_convention"):
        adapter.create_axitra_source_from_h5(point_source_file)


def test_axitra_convolves_each_source_and_applies_unit_and_time_scaling(axitra_backend):
    adapter, external = axitra_backend
    parameters = SimpleNamespace(duration=4, fmax=1)
    stfs = np.array([[0, 1, 1, 0], [1, 0, 0, 0]])
    history = np.zeros((2, 8))
    green = np.zeros((1, 8))
    green[0, 0] = 1
    external.moment.conv.return_value = (
        np.arange(8) * 0.5,
        green,
        2 * green,
        3 * green,
    )

    dt, result = adapter.generate_synthetics_from_axitra_green_functions(
        parameters, 0.5, stfs, history, 1, "acceleration"
    )

    assert dt == 0.5
    expected = [0.5, 0.5, 0.5, 0, 0, 0, 0, 0]
    for scale, component in enumerate(result, start=1):
        np.testing.assert_allclose(component, scale * np.array(expected), atol=1e-14)
    requests = external.moment.conv.call_args_list
    assert len(requests) == 2
    for request, delays in zip(requests, [[0, 1e10], [1e10, 0]]):
        np.testing.assert_array_equal(request.args[1][:, -1], delays)
        assert request.kwargs == {"source_type": 4, "t0": 0.5, "unit": 3}
    np.testing.assert_array_equal(history, np.zeros((2, 8)))


def test_axitra_projects_receivers_and_builds_station_stream(
    axitra_backend, point_source_file, tmp_path
):
    adapter, external = axitra_backend
    model_path = tmp_path / "velocity.txt"
    model_path.write_text("2000 5000 2800 2500\n0 6000 3500 2700\n")
    parameters = external.moment.green.return_value
    parameters.duration = 4
    parameters.fmax = 1
    green = np.zeros((2, 8))
    green[:, 0] = [1, 2]
    external.moment.conv.return_value = (
        np.arange(8) * 0.5,
        green,
        3 * green,
        5 * green,
    )
    origin = UTCDateTime("2020-01-02")
    stations = {"XX.A": (12, 45), "XX.B": (12.1, 45)}

    (traces,) = adapter.generate_synthetics_axitra(
        [point_source_file], stations, origin, "velocity", 1, 4, model_path, tmp_path
    )

    request = external.Axitra.call_args
    _, receivers, sources = request.args
    np.testing.assert_allclose(sources, [[1, 0, 0, 1500]], atol=1e-8)
    np.testing.assert_allclose(receivers[:, 0], [1, 2])
    np.testing.assert_allclose(receivers[0, 1:], [0, 0, 0], atol=1e-8)
    assert receivers[1, 2] == pytest.approx(7881, abs=5)
    assert request.kwargs["axpath"] == tmp_path
    assert not request.kwargs["latlon"]
    assert [trace.id for trace in traces] == [
        "XX.A..N",
        "XX.A..E",
        "XX.A..Z",
        "XX.B..N",
        "XX.B..E",
        "XX.B..Z",
    ]
    assert all(
        trace.stats.starttime == origin and trace.stats.delta == 0.5 for trace in traces
    )
    np.testing.assert_allclose(
        [trace.data[1] for trace in traces], [0.5, 1.5, 2.5, 1, 3, 5]
    )
    parameters.clean.assert_called_once_with()
