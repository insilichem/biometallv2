import pytest
from pytest import approx
import numpy as np
from biometallv2.modules import grid

testdata = [
    ([-4.3311, -6.3593, 15.3793], 29.6255, 1.0, 107392, [24.2902, 22.2620, 44.0006], [-32.9524, -34.9806, -13.2420]),
    ([12.8607, 37.3031, 18.2772], 47.2562, 1.0, 434407, [60.1169, 83.5539, 65.5334], [-34.3955, -9.9531, -28.979]),
    ([8.1566, 10.4758, 13.9826], 38.4276, 1.0, 229489, [46.5842, 48.9034, 52.4102], [-30.271, -27.9518, -24.445]),
    ([-4.3311, -6.3593, 15.3793], 5.0, 0.2, 65202, [0.6689, -1.3593, 20.3793], [-9.3311, -11.1593, 10.3793]),
    ([12.8607, 37.3031, 18.2772], 6.0, 0.2, 113022, [18.6607, 43.3031, 24.2772], [6.8607, 31.3031, 12.2772]),
    ([8.1566, 10.4758, 13.9826], 7.0, 0.2, 179503, [15.1566, 17.4758, 20.9826], [1.1566, 3.4758, 6.9826]),
    ([-4.3311, -6.3593, 15.3793], 0, 1.0, 1, [-4.3311, -6.3593, 15.3793], [-4.3311, -6.3593, 15.3793]),
]
@pytest.mark.parametrize("centroid,radius,step,len_grid,maxs,mins", testdata)

def test_generate_grid(centroid, radius, step, len_grid, maxs, mins):
    centroid = np.array(centroid)
    grid_object = grid.Grid()
    grid_object.generate_grid(centroid, radius, step)
    max_x = max([i[0] for i in grid_object.grid])
    max_y = max([i[1] for i in grid_object.grid])
    max_z = max([i[2] for i in grid_object.grid])
    min_x = min([i[0] for i in grid_object.grid])
    min_y = min([i[1] for i in grid_object.grid])
    min_z = min([i[2] for i in grid_object.grid])

    assert len_grid == len(grid_object.grid)
    assert maxs == approx(np.array([max_x, max_y, max_z]), abs=1e-3)
    assert mins == approx(np.array([min_x, min_y, min_z]), abs=1e-3)


testdata = [
    (203376, 4, 239, 2147483648, 33897),
    (86840, 4, 239, 2147483648, 21711),
    (43420, 4, 239, 2147483648, 10856),
    (21710, 4, 239, 2147483648, 5428),
    (10855, 4, 239, 2147483648, 2714),
    (5428, 4, 239, 2147483648, 1358),
    (203376, 2, 239, 2147483648, 67793),
    (86840, 2, 239, 2147483648, 43421),
    (43420, 2, 239, 2147483648, 21711),
    (21710, 2, 239, 2147483648, 10856),
    (10855, 2, 239, 2147483648, 5428),
    (5428, 2, 239, 2147483648, 2715),
    (203376, 1, 239, 2147483648, 101689),
    (86840, 1, 239, 2147483648, 86841),
    (43420, 1, 239, 2147483648, 43421),
    (21710, 1, 239, 2147483648, 21711),
    (10855, 1, 239, 2147483648, 10856),
    (5428, 1, 239, 2147483648, 5429),
]
@pytest.mark.parametrize("len_grid,n_cores,len_protein,optimize_to,result", testdata)

def test_chunk_size(len_grid, len_protein, n_cores, optimize_to, result):
    grid_object = grid.Grid()
    grid_object.grid = np.array([0 for _ in range(len_grid)])

    chunk_size = grid_object._chunk_size(len_protein, n_cores, optimize_to)

    assert result == chunk_size


testdata = [
    ([8.1566, 10.4758, 13.9826], 38.4276, 1.0, 200, 4, 5, 45898, 45897),
    ([8.1566, 10.4758, 13.9826], 38.4276, 1.0, 200, 2, 3, 76497, 76495),
    ([8.1566, 10.4758, 13.9826], 38.4276, 1.0, 200, 1, 2, 114745, 114744),
    ([-4.3311, -6.3593, 15.3793], 5.0, 0.2, 400, 4, 4, 16301, 16299),
    ([-4.3311, -6.3593, 15.3793], 5.0, 0.2, 400, 2, 2, 32602, 32600),
    ([-4.3311, -6.3593, 15.3793], 5.0, 0.2, 400, 1, 1, 65202, 65202),
]

@pytest.mark.parametrize("centroid,radius,step,len_protein,n_cores,n_chunks,len_chunk_0,len_chunk_n", testdata)

def test_generate_chunks(centroid, radius, step, len_protein, n_cores, n_chunks, len_chunk_0, len_chunk_n):
    centroid = np.array(centroid)
    grid_object = grid.Grid()
    grid_object.generate_grid(centroid, radius, step)
    grid_object.generate_chunks(len_protein, n_cores)

    assert n_chunks == len(grid_object.chunks)
    assert len_chunk_0 == len(grid_object.chunks[0])
    assert len_chunk_n == len(grid_object.chunks[-1])