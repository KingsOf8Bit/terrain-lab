import numpy as np
import pytest

from coarse_world.water import water_metrics


@pytest.mark.parametrize("shape", [(64,64), (52,88)])
def test_gateway_distinct_from_basin_and_isolated_pond(shape):
    land = np.ones(shape, bool)
    land[6:45, 2:34] = False
    land[12:27, 42:57] = False
    land[18:21, 32:45] = False
    land[32:40, 43:51] = False
    metrics, distance, escape = water_metrics(land)
    assert metrics["closed_cells"] == 64
    assert len(metrics["basins"]) == 1
    basin = metrics["basins"][0]
    assert basin["basin_width"] == 15
    assert basin["gateway_width"] == 3
    assert escape[35,46] == 0
    assert escape[19,49] == 2
    assert distance[19,49] == 8
    shift = (-19,-38)
    other, d, e = water_metrics(np.roll(land, shift, (0,1)))
    np.testing.assert_array_equal(np.roll(distance, shift, (0,1)), d)
    np.testing.assert_array_equal(np.roll(escape, shift, (0,1)), e)
    assert other["basins"][0]["gateway_width"] == 3


def test_widest_exit_beats_a_narrower_shortcut():
    land = np.ones((90,100), bool)
    land[8:80, 5:47] = False
    land[15:40, 60:85] = False
    land[22, 46:62] = False
    land[30:35, 46:62] = False
    metrics, _, escape = water_metrics(land)
    assert metrics["basins"][0]["gateway_width"] == 5
    assert escape[25,70] == 3
