from unittest.mock import Mock

import h5py
import numpy as np
import pytest
from obspy import UTCDateTime
from pyproj import Transformer

from seismic_waveform_factory.simulation import pyprop8 as backend

START = UTCDateTime("2020-01-02")


def test_point_source_conversion_maps_rtp_tensor_and_depth(point_source_file):
    with h5py.File(point_source_file, "r+") as data:
        data["moment_tensors"][0] = np.arange(1, 7) * 1e15

    transformer, (source,), dt, rates = backend.create_pyprop8_source_list_from_h5(
        point_source_file
    )

    assert transformer is None
    assert (source.x, source.y, source.dep) == (12, 45, 1.5)
    np.testing.assert_allclose(
        np.squeeze(source.Mxyz), [[3, -6, 5], [-6, 2, -4], [5, -4, 1]]
    )
    np.testing.assert_array_equal(rates, [[0, 1, 1, 0]])
    assert dt == 0.5


def test_pyprop8_rejects_projected_source_file(point_source_file):
    with h5py.File(point_source_file, "r+") as data:
        data.attrs["coordinates_convention"] = "projected"

    with pytest.raises(AssertionError):
        backend.create_pyprop8_source_list_from_h5(point_source_file)


def test_receiver_projection_converts_meters_to_kilometers(monkeypatch):
    receiver = Mock()
    monkeypatch.setattr(backend.pp, "ListOfReceivers", receiver)
    transformer = Transformer.from_crs(4326, 3857, always_xy=True)

    result = backend.create_pyprop8_receivers({"XX.A": (10, 0)}, transformer)

    assert result is receiver.return_value
    x, y, depth = receiver.call_args.args
    np.testing.assert_allclose(x, [1113.1949079])
    np.testing.assert_allclose(y, [0])
    assert depth == 0
    assert receiver.call_args.kwargs == {"geometry": "cartesian"}


@pytest.mark.parametrize(
    ("kind", "expected"),
    [
        ("displacement", [0, 0.5, 0.5, 0, 0, 0]),
        ("velocity", [1, 0.5, -0.5, -0.5, 0, 0]),
        ("acceleration", [-1, -1.5, -1, 0.5, 0.5, 0]),
    ],
)
def test_backend_convolves_stf_and_generates_ordered_station_traces(
    point_source_file, tmp_path, monkeypatch, kind, expected
):
    model_path = tmp_path / "velocity.txt"
    model_path.write_text("2000 5000 2800 2500\n0 6000 3500 2700\n")
    model = Mock()
    monkeypatch.setattr(backend.pp, "LayeredStructureModel", model)
    green = np.zeros((1, 2, 3, 6))
    green[0, :, :, 0] = [[1, 2, 3], [4, 5, 6]]
    compute = Mock(return_value=(np.arange(6) * 0.5, green))
    monkeypatch.setattr(backend.pp, "compute_seismograms", compute)

    (result,) = backend.generate_synthetics_pyprop8(
        [point_source_file],
        {"XX.A": (12, 45), "YY.B": (13, 46)},
        START,
        kind,
        2,
        3,
        model_path,
    )

    np.testing.assert_allclose(
        model.call_args.args[0], [[2, 5, 2.8, 2.5], [np.inf, 6, 3.5, 2.7]]
    )
    assert compute.call_args.args[3:] == (6, 0.5)
    assert [trace.id for trace in result] == [
        "XX.A..E",
        "XX.A..N",
        "XX.A..Z",
        "YY.B..E",
        "YY.B..N",
        "YY.B..Z",
    ]
    for scale, trace in enumerate(result, start=1):
        assert trace.stats.starttime == START
        assert trace.stats.delta == 0.5
        np.testing.assert_allclose(trace.data, scale * np.array(expected), atol=1e-12)
