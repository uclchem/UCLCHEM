import subprocess


def test_compilation(tmp_path):
    # Check that fortran is present:
    result = subprocess.run(
        "gfortran --version",
        shell=True,
        text=True,
        capture_output=True,
        check=True,
    )

    assert result.returncode == 0, (
        f"gfortran installation failed:\n{result.stdout}\n{result.stderr}"
    )

    result = subprocess.run(
        "make clean",
        shell=True,
        text=True,
        capture_output=True,
        cwd="src/fortran_src",
        check=True,
    )
    assert result.returncode == 0, (
        f"'make clean' failed:\n{result.stdout}\n{result.stderr}"
    )

    result = subprocess.run(
        "make",
        shell=True,
        text=True,
        capture_output=True,
        cwd="src/fortran_src",
        check=True,
    )
    assert result.returncode == 0, f"'make' failed:\n{result.stdout}\n{result.stderr}"

    param_dict = {"initialTemp": 10, "initialDens": 10000.0, "finalTime": 1e4}
    with (tmp_path / "param_dict.txt").open(mode="w") as param_dict_file:
        param_dict_file.write(str(param_dict).lower())
        param_dict_file.flush()

        result = subprocess.run(
            f"./uclchem CLOUD {param_dict_file.name}",
            shell=True,
            text=True,
            capture_output=True,
            cwd=".",
            check=True,
        )
    assert result.returncode == 0, (
        f"'./uclchem CLOUD <param_dict_path>' failed:\n{result.stdout}\n{result.stderr}"
    )
