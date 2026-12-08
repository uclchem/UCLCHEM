import os
import warnings

import numpy as np
import pytest

from uclchem.utils import (
    get_dtype,
    get_fuzzy_unknown_keys,
    get_lowercase_copy,
    get_number_of_workers,
    remove_keys_with_none,
    would_overflow,
)

get_dtypes_data = [
    ("fp64", np.float64),
    ("fp32", np.float32),
    ("fp16", np.float16),
    (np.float64, np.float64),
    (np.dtype(np.float64), np.dtype(np.float64)),
]


@pytest.mark.parametrize(("input_dtype", "expected"), get_dtypes_data)
def test_get_dtype(input_dtype, expected):
    assert get_dtype(input_dtype) == expected


test_get_fuzzy_unknown_keys_data = [
    (["abcd"], ["abce", "d"], {("abcd", "abce")}),
    (["abcd"], ["abcd", "d"], set()),
    (["abcdE"], ["abcde", "d"], set()),
]


@pytest.mark.parametrize(
    ("keys", "expected_keys", "expected_unknown"), test_get_fuzzy_unknown_keys_data
)
def test_get_fuzzy_unknown_keys(keys, expected_keys, expected_unknown):
    unknown_keys = get_fuzzy_unknown_keys(keys, expected_keys)
    assert unknown_keys == expected_unknown


overflow_data = [
    (0, np.float16, False),
    (0, np.float32, False),
    (0, np.float64, False),
    (np.finfo(np.float64).max, np.float64, False),
    (np.finfo(np.float64).max, np.float32, True),
    (np.finfo(np.float32).max, np.float16, True),
    (-np.finfo(np.float64).max, np.float64, False),
    (-np.finfo(np.float64).max, np.float32, True),
    (-np.finfo(np.float32).max, np.float16, True),
]


@pytest.mark.parametrize(("value", "dtype", "expected"), overflow_data)
def test_would_overflow(value, dtype, expected):
    assert would_overflow(value, dtype) == expected


get_lowercase_copy_data = [
    ({}, {}),
    ({"a": "b"}, {"a": "b"}),
    ({"a": "A"}, {"a": "A"}),
    ({"A": "A"}, {"a": "A"}),
    ({"A": "A", "b": "B"}, {"a": "A", "b": "B"}),
    ({"A": "A", "B": "B"}, {"a": "A", "b": "B"}),
]


@pytest.mark.parametrize(("dct", "expected_dct"), get_lowercase_copy_data)
def test_get_lowercase_copy(dct, expected_dct):
    assert get_lowercase_copy(dct) == expected_dct


remove_keys_with_none_data = [
    ({}, {}),
    ({"a": None}, {}),
    ({"a": "None"}, {"a": "None"}),
    ({"a": ""}, {"a": ""}),
    ({"a": None, "b": "B"}, {"b": "B"}),
]


@pytest.mark.parametrize(("dct", "expected_dct"), remove_keys_with_none_data)
def test_remove_keys_with_none(dct, expected_dct):
    assert remove_keys_with_none(dct) == expected_dct


get_number_of_workers_data = [
    (-1, 5, 4),
    (-1, 2, 1),
    (1, 5, 1),
    (4, 5, 4),
]


@pytest.mark.parametrize(
    ("max_workers", "cpu_count", "expected_workers"), get_number_of_workers_data
)
def test_get_number_of_workers(max_workers, cpu_count, expected_workers, monkeypatch):
    monkeypatch.setattr(os, "cpu_count", lambda: cpu_count)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        num_workers = get_number_of_workers(max_workers)
    assert num_workers == expected_workers


get_number_of_workers_warns_data = [
    (8, 5),
    (5, 4),
    (4, 4),
]


@pytest.mark.parametrize(("max_workers", "cpu_count"), get_number_of_workers_warns_data)
def test_get_number_of_workers_warns(max_workers, cpu_count, monkeypatch):
    monkeypatch.setattr(os, "cpu_count", lambda: cpu_count)
    with pytest.warns(
        UserWarning,
        match="which is higher than or equal to the number of physical CPU cores on the system",
    ):
        num_workers = get_number_of_workers(max_workers)
    assert num_workers == cpu_count - 1


def test_get_number_of_workers_errors_if_cpu_count_none_and_no_workers_passed(
    monkeypatch,
):
    monkeypatch.setattr(os, "cpu_count", lambda: None)
    with pytest.raises(RuntimeError):
        get_number_of_workers()
