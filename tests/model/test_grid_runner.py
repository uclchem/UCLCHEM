from collections import defaultdict
from itertools import product

import numpy as np
import pandas as pd
import pytest

import uclchem
from tests.constants import UCLCHEM_ROOT_DIR
from uclchem.constants import SECONDS_PER_YEAR

grid_runner_test_data = list(product(("", "prefix"), (False, True)))


@pytest.mark.parametrize(("prefix", "in_memory"), grid_runner_test_data)
def test_grid_matches_individual(prefix, in_memory, tmp_path):
    dictionaries = {
        "param_dict": {
            "initialTemp": [10, 20, 30],
            "initialDens": [1e4, 1e3, 1e2],
            "finalTime": [1e2, 1e2, 1e2],
        }
    }
    grid = uclchem.model.GridRunner(
        "Cloud",
        dictionaries,
        create_grid=False,
        max_workers=3,
        grid_file=None if in_memory else tmp_path,
        model_name_prefix=prefix,
        delay_run=True,
    )

    assert grid._in_memory == in_memory

    assert grid.num_models == 3

    grid.run()
    if in_memory:
        for model_idx in range(grid.num_models):
            assert isinstance(grid.models[model_idx]["object"], uclchem.model.Cloud)
    else:
        for model_idx in range(grid.num_models):
            assert grid.models[model_idx]["object"] is None

    for idx, grid_model in zip(
        range(len(dictionaries["param_dict"]["initialTemp"])),
        grid.get_models(),
        strict=True,
    ):
        param_dict = {
            key: values[idx] for key, values in dictionaries["param_dict"].items()
        }
        model = uclchem.model.Cloud(param_dict)

        assert np.allclose(model.physics_array, grid_model.physics_array)
        assert np.allclose(model.chemical_abun_array, grid_model.chemical_abun_array)


create_grid_data = [
    ([10], [1e3]),
    ([10, 20], [1e3, 1e4]),
    ([10, 20, 30, 40], [1e3, 1e4]),
    ([10, 20, 30, 40], [1e3]),
]


@pytest.mark.parametrize(("temperatures", "densities"), create_grid_data)
def test_grid_runner_create_grid(temperatures, densities):
    grid = uclchem.model.GridRunner(
        "Cloud",
        {"param_dict": {"initialTemp": temperatures, "initialDensity": densities}},
        create_grid=True,
        delay_run=True,
    )
    pending = list(
        uclchem.model.GridRunner.grid_iter(
            grid.full_parameters,
            list(grid.parameters_to_grid.keys()),
            grid.flat_grids,
            grid.model_type,
        )
    )
    assert len(pending) == grid.num_models == len(temperatures) * len(densities)
    for param_dict in pending:
        assert param_dict["param_dict"]["initialTemp"] in temperatures
        assert param_dict["param_dict"]["initialDensity"] in densities


def test_invalid_model_name_raises(tmp_path):
    dictionaries = {
        "param_dict": {
            "initialTemp": [10, 20, 30],
            "initialDens": [1e4, 1e3, 1e2],
            "finalTime": [1e2, 1e2, 1e2],
        }
    }
    with pytest.raises(uclchem.model.UnknownModelError):
        _ = uclchem.model.GridRunner(
            "UNKNOWN_MODEL",
            dictionaries,
            delay_run=True,
            grid_file=tmp_path,
        )


NEATH_COLUMNS = [
    "time",
    "x",
    "y",
    "z",
    "density",
    "vx",
    "vy",
    "vz",
    "Tgas",
    "xH2",
    "xCO",
    "N_H",
    "N_H2",
    "N_CO",
]


def test_grid_runner_postprocessing(tmp_path):
    df = pd.read_csv(
        UCLCHEM_ROOT_DIR / "examples/fortran_cli/neath_small_data.out",
        sep=r"\s+",
        header=None,
        dtype=np.float64,
    )
    df.columns = NEATH_COLUMNS
    df["time"] /= SECONDS_PER_YEAR  # Convert time to years
    df = df.where(df["time"] < 1e4)  # Only take short time
    df["particle_id"] = (df["time"] == 0).astype(int).cumsum()
    particle_ids = df["particle_id"].unique()

    models = []
    for particle_id in particle_ids:
        particle_df = df.query(f"particle_id == {particle_id}")

        model = uclchem.model.Postprocess(
            param_dict={},
            time_array=particle_df["time"].to_numpy(),
            density_array=particle_df["density"].to_numpy(),
            gas_temperature_array=particle_df["Tgas"].to_numpy(),
            dust_temperature_array=particle_df["Tgas"].to_numpy(),
            zeta_array=1.0,
            radfield_array=1.0,
            coldens_H_array=particle_df["N_H"].to_numpy(),
            coldens_H2_array=particle_df["N_H2"].to_numpy(),
            coldens_CO_array=particle_df["N_CO"].to_numpy(),
            coldens_C_array=0.0,
        )
        model.check_error(only_error=True)
        models.append(model)

    def _create_parameter_dictionary(
        dataframes: list[pd.DataFrame],
    ) -> dict[str, list[np.ndarray]]:
        param_dict = defaultdict(list)
        for df in dataframes:
            ones = np.full(df["time"].to_numpy().shape, 1.0)
            zeros = np.full(df["time"].to_numpy().shape, 0.0)

            param_dict["time_array"].append(df["time"].to_numpy())
            param_dict["density_array"].append(df["density"].to_numpy())
            param_dict["gas_temperature_array"].append(df["Tgas"].to_numpy())
            param_dict["dust_temperature_array"].append(df["Tgas"].to_numpy())
            param_dict["zeta_array"].append(ones)
            param_dict["radfield_array"].append(ones)
            param_dict["coldens_H_array"].append(df["N_H"].to_numpy())
            param_dict["coldens_H2_array"].append(df["N_H2"].to_numpy())
            param_dict["coldens_CO_array"].append(df["N_CO"].to_numpy())
            param_dict["coldens_C_array"].append(zeros)
        return param_dict

    param_dict = _create_parameter_dictionary(
        [df.query(f"particle_id == {particle_id}") for particle_id in particle_ids]
    )

    grid = uclchem.model.GridRunner(
        model_type="Postprocess",
        full_parameters={"param_dict": {}, **param_dict},
        create_grid=False,
        max_workers=2,
        delay_run=True,
        grid_file=tmp_path / "grid.h5",
    )
    assert grid.num_models == len(particle_ids)

    grid.run()

    grid_models = list(grid.get_models())
    assert len(grid_models) == grid.num_models
    for grid_model, model in zip(grid_models, models, strict=True):
        assert np.allclose(grid_model.physics_array, model.physics_array)
        assert np.allclose(grid_model.chemical_abun_array, grid_model.chemical_abun_array)


def test_grid_runner_starting_chemistry(tmp_path):
    num_models = 3
    final_time = 1e2

    num_species = len(uclchem.model.get_species())

    rng = np.random.default_rng()
    starting_chemistries = [rng.random(num_species) for _ in range(num_models)]

    grid = uclchem.model.GridRunner(
        model_type="Cloud",
        full_parameters={
            "param_dict": {"finalTime": [final_time] * num_models},
            "starting_chemistry": starting_chemistries,
        },
        delay_run=True,
        max_workers=3,
        create_grid=False,
        grid_file=tmp_path / "grid.h5",
    )

    assert grid.num_models == num_models

    grid.run()

    for _model_idx, starting_chemistry, grid_model in zip(
        range(num_models), starting_chemistries, grid.get_models(), strict=True
    ):
        model = uclchem.model.Cloud(
            {"finalTime": final_time},
            starting_chemistry=starting_chemistry,
        )

        assert model.get_joined_dataframes().equals(grid_model.get_joined_dataframes())


def test_grid_runner_starting_chemistry_cartesian(tmp_path):
    num_starting_chemistries = 2

    num_species = len(uclchem.model.get_species())
    initial_densities = [1e2, 1e3]
    final_time = 1e2

    rng = np.random.default_rng()
    starting_chemistries = [
        rng.random(num_species) for _ in range(num_starting_chemistries)
    ]

    grid = uclchem.model.GridRunner(
        model_type="Cloud",
        full_parameters={
            "param_dict": {"initialDens": initial_densities, "finalTime": [final_time]},
            "starting_chemistry": starting_chemistries,
        },
        delay_run=True,
        max_workers=2,
        create_grid=True,
        grid_file=tmp_path / "grid.h5",
    )

    expected_num_models = num_starting_chemistries * len(initial_densities)
    assert grid.num_models == expected_num_models

    grid.run()

    grid_models = grid.get_models()
    for density in initial_densities:
        for starting_chemistry in starting_chemistries:
            model = uclchem.model.Cloud(
                {"finalTime": final_time, "initialDens": density},
                starting_chemistry=starting_chemistry,
            )

            assert model.get_joined_dataframes().equals(
                next(grid_models).get_joined_dataframes()
            )


def test_sequential_grid_runner(tmp_path):
    models_to_run = [
        {
            "Cloud": {
                "param_dict": {
                    "freefall": False,
                    "initialDens": np.logspace(2, 3, 2),
                    "initialTemp": 10.0,
                    "finalTime": 1e2,
                }
            }
        },
        {
            "Cloud": {
                "param_dict": {
                    "endAtFinalDensity": False,
                    "freefall": True,
                    "finalDens": np.logspace(4, 5, 2),
                    "initialTemp": 10.0,
                    "finalTime": 1.0e5,
                },
            }
        },
    ]
    complex_grid = uclchem.model.GridRunner(
        model_type="SequentialRunner",
        full_parameters=models_to_run,
        grid_file=tmp_path / "grid_complex.h5",
        delay_run=True,
        max_workers=2,
    )
    assert complex_grid.num_models == 4
    complex_grid.run()
    for model in complex_grid.models:
        for stage in [0, 1]:
            assert model[f"{stage}_Cloud"]["Successful"]
