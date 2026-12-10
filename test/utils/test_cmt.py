import json

import h5py
import numpy as np
import pytest

from seismic_waveform_factory.utils.cmt import (
    NED2RTP,
    RTP2NED,
    compute_moment_tensor,
    compute_seismic_moment,
    compute_slices_array,
    compute_slices_array_enforcing_dx,
    write_point_source_file,
)


def test_moment_tensor_components_and_scalar_moment():
    ned = np.array([1, 2, 3, 4, 5, 6])

    (rtp,) = NED2RTP(ned[None, :])

    np.testing.assert_array_equal(rtp, [3, 1, 2, 5, -6, -4])
    np.testing.assert_array_equal(RTP2NED(rtp), ned)
    faces = np.array([[[0, 0, 0, 3, 0, 0], [0, 0, 0, 5, 0, 0]]])
    (combined,) = compute_moment_tensor(faces)
    np.testing.assert_array_equal(combined, [0, 0, 0, 8, 0, 0])
    assert compute_seismic_moment(combined) == pytest.approx(8)


def test_slices_use_slipping_extent_and_include_the_last_coordinate():
    coordinates = np.array([-1000, 0, 3000, 9000])
    slip = np.array([0.0, 2.0, 2.0, 0.1])

    fixed_count = compute_slices_array(coordinates, slip, 2, 0.5)
    fixed_spacing = compute_slices_array_enforcing_dx(coordinates, slip, 2, 0.5)

    np.testing.assert_allclose(fixed_count, [0, 1500.15, 3000.3])
    np.testing.assert_allclose(fixed_spacing, fixed_count)
    assert np.diff(fixed_spacing).max() < 2000


def test_constant_coordinate_still_fits_in_half_open_slice():
    edges = compute_slices_array(np.array([23, 23]), np.array([1, 2]), 1, 0)

    assert edges[0] <= 23 < edges[-1]
    assert edges == pytest.approx([23, 23])


def test_slicing_rejects_slip_at_or_below_threshold():
    coordinates = np.array([0, 1])
    slip = np.array([0.0, 0.5])

    with pytest.raises(ValueError, match="No fault elements exceed"):
        compute_slices_array(coordinates, slip, 2, 0.5)
    with pytest.raises(SystemExit) as exc:
        compute_slices_array_enforcing_dx(coordinates, slip, 2, 0.5)
    assert exc.value.code == 0


@pytest.mark.parametrize(
    ("projection", "convention", "is_potency"),
    [(None, "projected", False), ("EPSG:4326", "geographic", True)],
)
def test_point_source_file_preserves_segment_alignment(
    tmp_path, projection, convention, is_potency
):
    sources = {
        8: {
            "moment_tensors": [[1, 2, 3, 4, 5, 6], [6, 5, 4, 3, 2, 1]],
            "moment_rate_functions": np.array([[0, 1], [1, 0]]),
            "locations": [[1, 2, 3], [4, 5, 6]],
            "segment_indices": [11, 12],
        },
        3: {
            "moment_tensors": [[7, 8, 9, 10, 11, 12]],
            "moment_rate_functions": np.array([[0.5, 0.5]]),
            "locations": [[7, 8, 9]],
            "segment_indices": [4],
        },
    }
    path = tmp_path / "sources.h5"
    args = {"fault": "rupture"}

    write_point_source_file(
        path, sources, 0.25, projection, is_potency, json.dumps(args)
    )

    with h5py.File(path) as result:
        np.testing.assert_array_equal(result["fault_tags"][:], [8, 8, 3])
        np.testing.assert_array_equal(result["segment_indices"][:], [11, 12, 4])
        np.testing.assert_array_equal(
            result["moment_tensors"][:],
            [[1, 2, 3, 4, 5, 6], [6, 5, 4, 3, 2, 1], [7, 8, 9, 10, 11, 12]],
        )
        np.testing.assert_array_equal(
            result["xyz"][:], [[1, 2, 3], [4, 5, 6], [7, 8, 9]]
        )
        np.testing.assert_array_equal(
            result["normalized_moment_rates"][:], [[0, 1], [1, 0], [0.5, 0.5]]
        )
        np.testing.assert_array_equal(result["dt"][:], [0.25])
        assert result.attrs["coordinates_convention"] == convention
        assert bool(result.attrs["is_potency"]) is is_potency
        assert json.loads(result["args_json"].asstr()[()]) == args


def test_rejects_empty_point_source_file(tmp_path):
    path = tmp_path / "empty.h5"

    with pytest.raises(ValueError, match="point_sources cannot be empty"):
        write_point_source_file(path, {}, 0.25, None, False, "{}")

    assert not path.exists()
