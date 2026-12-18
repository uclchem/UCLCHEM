import pytest
import uclchemwrap

coefficient_parser_data = [
    ({0: 1, 1: 2}),
]


@pytest.mark.parametrize("dictionary", coefficient_parser_data)
def test_coefficient_parser(dictionary):
    array = uclchemwrap.uclchemwrap.coefficientparser(str(dictionary))
    print(array)
