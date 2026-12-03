"""Game map affordances. These masks never update routing or land."""
import numpy as np

from environment.grid import east, west, south, north


def freshwater_access(channel, lake, sea):
    """Adjacent perennial reaches or overflowing lakes, excluding seawater."""
    source = ((channel & 16) != 0) | (lake == 2)
    near = source | north(source) | south(source) | east(source) | west(source)
    return np.where(sea | (lake == 1), 0, np.where(source, 2, near)).astype("u1")
