import subprocess
import sys
from pathlib import Path

import pytest

from uclchem.makerates import run_makerates


@pytest.mark.timeout(600)
def test_package_installation():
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

    # Install the package using pip
    install_command = f"{sys.executable} -m pip install ."
    result = subprocess.run(
        install_command, shell=True, text=True, capture_output=True, check=True
    )

    # Check if the installation was successful
    assert result.returncode == 0, (
        f"Package installation failed:\n{result.stdout}\n{result.stderr}"
    )

    # Import the package and test if it can be imported
    try:
        import uclchem
    except ImportError as e:
        pytest.fail(f"Failed to import the installed package, with ImportError: {e}")

    # Test generating a network with the small_chemistry configuration
    try:
        settings_path = (
            Path(__file__).parent / "networks" / "small_chemistry" / "user_settings.yaml"
        )
        # run_makerates will automatically find the project src/ directory
        run_makerates(str(settings_path), write_files=True)
    except Exception as e:
        pytest.fail(f"Installing an alternative network failed: {e}")

    result = subprocess.run(
        install_command, shell=True, text=True, capture_output=True, check=True
    )

    # Check if the installation was successful
    assert result.returncode == 0, (
        f"Package installation w/ small network failed:\n{result.stdout}\n{result.stderr}"
    )

    # Import the package and test if it can be imported
    try:
        import uclchem  # ruff: ignore[unused-import]
    except ImportError:
        pytest.fail("Failed to import the installed package")
