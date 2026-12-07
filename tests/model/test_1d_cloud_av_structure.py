import numpy as np
import pytest

import uclchem


@pytest.mark.parametrize("run_type", ["managed", "external"])
def test_1d_cloud_correct_av(run_type):
    param_dict = {
        "freefall": False,
        "initialDens": 1e4,  # cm^-3
        "initialTemp": 10.0,  # K
        "finalTime": 1e1,  # yr
        "rout": 0.1,  # pc
        "baseAv": 1.0,
        "points": 5,
        "parcelStoppingMode": 0,
    }

    cloud = uclchem.model.Cloud(param_dict=param_dict, run_type=run_type)
    if run_type == "external":
        cloud.run()

    # Should be sorted in reverse order, because 1 is core, N is edge.
    for timepoint in range(np.shape(cloud.physics_array)[0]):
        time = cloud.physics_array[timepoint, 0, 0]
        av = cloud.physics_array[timepoint, :, 4]
        gradient = np.diff(av)
        assert np.all(gradient < 0), (
            f"av should be monotonically decreasing, but at {time=} years (idx {timepoint}) got {gradient=}"
        )
        assert np.allclose(gradient, gradient[0]), (
            f"av should have consistent spacing, but at {time=} years (idx {timepoint}) got {gradient=}"
        )


def test_1d_cloud_correct_column_densities():
    points = 8
    param_dict = {
        "freefall": False,
        "initialDens": 1e4,  # cm^-3
        "initialTemp": 10.0,  # K
        "finalTime": 1e3,  # yr
        "rout": 0.5,  # pc
        "baseAv": 0.1,
        "radfield": 100.0,  # Habing
        "points": points,
        "parcelStoppingMode": 0,
    }

    cloud = uclchem.model.Cloud(param_dict=param_dict, run_type="external")
    cloud.run()
    df = cloud.get_joined_dataframes()
    final = df[df.Time == df.Time.max()].sort_values("Point")

    # Each parcel as an independent single-point model with the same column to the edge
    for k in range(1, points + 1):
        single = uclchem.model.Cloud(
            param_dict={
                **param_dict,
                "points": 1,
                "rout": (points - k + 1) * param_dict["rout"] / points,
            },
            run_type="external",
        )
        single.run()
        result = single.get_joined_dataframes()
        ref = result.iloc[-1]
        row = final[final.Point == k].iloc[0]
        assert np.isclose(row["Av"], ref["Av"], atol=1e-9)
        assert np.isclose(row["C+"], ref["C+"], atol=1e-6)
        assert np.isclose(row["CO"], ref["CO"], atol=1e-6)
>>>>>>> develop
