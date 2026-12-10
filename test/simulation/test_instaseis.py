from types import SimpleNamespace
from unittest.mock import Mock

import h5py
import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime

pytest.importorskip("instaseis")
from seismic_waveform_factory.simulation import instaseis as backend

START = UTCDateTime("2020-01-02")


@pytest.fixture
def database(monkeypatch):
    impulse = np.zeros(16)
    impulse[0] = 1

    def seismograms(receiver, components, **kwargs):
        traces = [
            Trace(
                impulse.copy(),
                {
                    "network": receiver.network,
                    "station": receiver.station,
                    "channel": "LX" + component,
                    "delta": 0.5,
                },
            )
            for component in components
        ]
        return Stream(traces)

    db = Mock(
        info=SimpleNamespace(
            dt=0.5, sliprate=np.array([1.0]), velocity_model="test", period=2
        )
    )
    db.get_seismograms.side_effect = seismograms
    db.get_seismograms_finite_source.side_effect = seismograms
    monkeypatch.setattr(backend.instaseis, "open_db", Mock(return_value=db))
    return db


def test_finite_source_preserves_tensor_and_converts_latitude(
    point_source_file, database
):
    (source,) = backend.create_finite_source_from_h5(
        database, point_source_file, START, None
    ).pointsources

    assert source.latitude == pytest.approx(44.8075768)
    assert source.longitude == 12
    assert source.depth_in_m == 1500
    assert source.origin_time == START
    assert source.m_tp == 2e15
    assert source.dt == 0.5
    np.testing.assert_array_equal(source.sliprate, [0, 1, 1, 0])


@pytest.mark.parametrize(
    ("convention", "projection", "xyz", "expected"),
    [
        ("geocentric", None, [[12, 45, -1500]], [[12, 45, -1500]]),
        ("projected", "EPSG:3857", [[1113194.90793274, 0, -1500]], [[10, 0, -1500]]),
        ("geographic", None, [[12, -45, -1500]], [[12, -44.8075768, -1500]]),
    ],
)
def test_coordinate_transform_preserves_depth(convention, projection, xyz, expected):
    result = backend.transform_to_spherical(
        np.array(xyz, dtype=float), projection, {"coordinates_convention": convention}
    )

    np.testing.assert_allclose(result, expected)


def test_coordinate_transform_rejects_missing_projection_and_unknown_convention():
    xyz = np.array([[0.0, 0.0, 0.0]])
    with pytest.raises(AssertionError, match="projection is not defined"):
        backend.transform_to_spherical(
            xyz, None, {"coordinates_convention": "projected"}
        )
    with pytest.raises(ValueError, match="unsupported"):
        backend.transform_to_spherical(
            xyz, None, {"coordinates_convention": "unsupported"}
        )


def test_resampling_preserves_total_slip_and_zero_signal():
    slip = np.array([0, 1, 2, 0])
    result = backend.resample_sliprate(slip, 1.0, 0.5, 8)

    assert len(result) == 8
    assert result.sum() * 0.5 == pytest.approx(3)
    np.testing.assert_array_equal(
        backend.resample_sliprate(np.zeros(4), 1.0, 0.5, 8), np.zeros(8)
    )


def test_reconvolution_with_impulse_sliprate_replaces_stf(database):
    pulse = np.zeros(16)
    pulse[2] = 1
    expected = np.zeros(16)
    expected[2:5] = [1, 2, 3]

    result = backend.fft_reconvolve_stf(database, pulse, [1, 2, 3])

    np.testing.assert_allclose(result, expected, atol=1e-14)
    database.info.sliprate = np.zeros(4)
    np.testing.assert_array_equal(
        backend.fft_reconvolve_stf(database, pulse, [1, 2, 3]), np.zeros(16)
    )


def test_classical_mode_reuses_mseed_cache(point_source_file, database, tmp_path):
    args = (
        "mock-db",
        [str(point_source_file)],
        {"XX.TEST": (13.0, 46.0)},
        START,
        "displacement",
        "ZN",
        tmp_path / "cache",
        None,
    )

    (computed,) = backend.generate_synthetics_instaseis(*args)
    (cached,) = backend.generate_synthetics_instaseis(*args)

    database.get_seismograms_finite_source.assert_called_once()
    request = database.get_seismograms_finite_source.call_args.kwargs
    assert request["receiver"].latitude < 46
    assert request["receiver"].longitude == 13
    assert request["kind"] == "displacement"
    assert request["components"] == "ZN"
    assert [trace.id for trace in computed] == ["XX.TEST..LXZ", "XX.TEST..LXN"]
    assert [trace.id for trace in cached] == [trace.id for trace in computed]
    for from_disk, original in zip(cached, computed):
        np.testing.assert_array_equal(from_disk.data, original.data)
        assert from_disk.stats.delta == original.stats.delta
    assert all(trace.stats.starttime == START for trace in cached)


def test_green_mode_reuses_in_memory_and_disk_cache(
    point_source_file, database, tmp_path
):
    cache = tmp_path / "cache"
    args = (
        "mock-db",
        [str(point_source_file), str(point_source_file)],
        {"XX.TEST": (13.0, 46.0)},
        START,
        "velocity",
        "Z",
        cache,
        None,
    )

    first, repeated = backend.generate_synthetics_instaseis(
        *args, modes=["green_functions"]
    )
    assert backend.get_unique_segments_per_tag(args[1]) == 1
    assert database.get_seismograms.call_count == 2
    assert first[0].id == "XX.TEST..LXZ"
    assert first[0].stats.source_depth_m == 1500
    assert np.max(np.abs(first[0].data)) > 0
    np.testing.assert_array_equal(repeated[0].data, first[0].data)

    from_disk, _ = backend.generate_synthetics_instaseis(
        *args, modes=["green_functions"]
    )
    assert database.get_seismograms.call_count == 2
    np.testing.assert_array_equal(from_disk[0].data, first[0].data)
    assert from_disk[0].stats.starttime == START

    with h5py.File(point_source_file, "r+") as data:
        data["xyz"][0, 2] = -2500

    with pytest.raises(ValueError, match="Mismatch in source_depth_m"):
        backend.generate_synthetics_instaseis(*args, modes=["green_functions"])


def test_hdf5_cache_replaces_existing_component(tmp_path):
    path = tmp_path / "greens.h5"
    args = (path, "XX.TEST", 3, (4, 5), 0)
    backend.save_greens_to_hdf5(*args, [Trace(np.array([1.0]))], "Z")
    backend.save_greens_to_hdf5(*args, [Trace(np.array([2.0, 3.0]))], "Z")

    cache = backend.load_hdf5_to_dict(path)

    (trace,) = backend.load_greens_from_hdf5_dict(cache, *args[1:], "Z")
    np.testing.assert_array_equal(trace.data, [2, 3])
    assert (
        backend.load_greens_from_hdf5_dict(cache, "XX.TEST", 3, (4, 5), 90, "Z") is None
    )


def test_invalid_mode_raises(database, tmp_path):
    with pytest.raises(ValueError, match="unknown instaseis modes"):
        backend.generate_synthetics_instaseis(
            "mock-db", [], {}, START, "velocity", "Z", tmp_path, None, modes=["other"]
        )
    database.get_seismograms.assert_not_called()


def test_usgs_source_drops_patches_at_or_below_moment_threshold(
    database, tmp_path, monkeypatch
):
    sources = [
        backend.instaseis.Source.from_strike_dip_rake(
            45, 12, 1500, strike=0, dip=90, rake=0, M0=moment
        )
        for moment in (100.0, 20.0, 10.0, 1.0)
    ]
    loaded = backend.instaseis.FiniteSource(pointsources=sources)
    read_file = Mock(return_value=loaded)
    monkeypatch.setattr(
        backend.instaseis.FiniteSource, "from_usgs_param_file", read_file
    )
    path = tmp_path / "source.param"

    filtered = backend.create_finite_source_from_usgs(
        database, path, M0_percentile_threshold=0.1
    )

    read_file.assert_called_once_with(path, dt=0.5)
    assert filtered.pointsources == sources[:2]
