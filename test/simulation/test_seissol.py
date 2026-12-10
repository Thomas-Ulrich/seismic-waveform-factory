import numpy as np
import pytest
from obspy import UTCDateTime

from seismic_waveform_factory.simulation.seissol import (
    collect_seissol_synthetics,
    read_seissol_receiver_file,
    stream_from_seissol_data,
)


@pytest.fixture
def receiver_prefix(tmp_path):
    prefix = tmp_path / "rupture"
    for receiver_id, longitude in [(1, 12.0), (2, 15.0)]:
        path = tmp_path / f"rupture-receiver-{receiver_id:05d}-rank0.dat"
        path.write_text(
            'TITLE = "receiver"\n'
            'VARIABLES = "Time", "v2", "v3", "v1"\n'
            f"# x {longitude}\n"
            "# y 45.0\n"
            "# z -100.0\n"
            "0 6 9 2\n"
            "0.5 8 10 4\n"
            "1 10 11 6\n"
        )
    return str(prefix)


def test_collect_synthetics_maps_components_and_fills_missing_stations(
    receiver_prefix,
):
    start = UTCDateTime("2020-01-01")
    stations = {"XX.DATA": (12.001, 45.0), "XX.MISSING": (13.0, 45.0)}

    (stream,) = collect_seissol_synthetics(
        [receiver_prefix], stations, "EPSG:4326", start, "velocity"
    )

    assert [trace.id for trace in stream] == [
        "XX.DATA..E",
        "XX.DATA..N",
        "XX.DATA..Z",
        "XX.MISSING..E",
        "XX.MISSING..N",
        "XX.MISSING..Z",
    ]
    assert all(trace.stats.starttime == start for trace in stream)
    for trace, values in zip(stream[:3], [[2, 4, 6], [6, 8, 10], [9, 10, 11]]):
        assert trace.stats.delta == 0.5
        np.testing.assert_array_equal(trace.data, values)
    for trace in stream[3:]:
        assert trace.stats.delta == 1.0
        np.testing.assert_array_equal(trace.data, [0, 0])


def test_read_missing_receiver_returns_none(receiver_prefix):
    assert read_seissol_receiver_file(receiver_prefix, 99) is None


@pytest.mark.parametrize(
    ("kind", "expected"),
    [("acceleration", [4, 4, 4]), ("displacement", [0, 1.5, 4])],
)
def test_convert_uvw_velocity_with_missing_components(kind, expected):
    samples = np.array([[0, 2], [0.5, 4], [1, 6]])

    (east,) = stream_from_seissol_data(
        "XX", "DATA", np.array(["Time", "u"]), samples, UTCDateTime(0), kind
    )

    assert east.stats.channel == "E"
    np.testing.assert_allclose(east.data, expected)


def test_rejects_unknown_waveform_kind():
    with pytest.raises(ValueError, match="unknown kind_vd pressure"):
        stream_from_seissol_data(
            "XX",
            "DATA",
            np.array(["Time", "u"]),
            np.array([[0, 2], [1, 4]]),
            UTCDateTime(0),
            "pressure",
        )
