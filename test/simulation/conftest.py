import json

import h5py
import pytest


@pytest.fixture
def point_source_file(tmp_path):
    path = tmp_path / "source.h5"
    with h5py.File(path, "w") as data:
        data.attrs["coordinates_convention"] = "geographic"
        data["xyz"] = [[12.0, 45.0, -1500.0]]
        data["moment_tensors"] = [[0, 0, 0, 0, 0, 2e15]]
        data["normalized_moment_rates"] = [[0.0, 1.0, 1.0, 0.0]]
        data["dt"] = [0.5]
        data["fault_tags"] = [3]
        data["segment_indices"] = [[4, 5]]
        data["args_json"] = json.dumps(
            {"DH": 10, "NZ": 2, "use_geometric_center": True, "slip_threshold": -2}
        )
    return path
