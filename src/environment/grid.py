"""Metric and topology for the periodic longitude, closed-pole raster."""
from dataclasses import dataclass

import numpy as np

from shelf import R, components, areas


@dataclass(frozen=True)
class Grid:
    shape: tuple[int, int]

    @property
    def latitude(self):
        h, _ = self.shape
        return (np.pi / 2 - (np.arange(h) + .5) * np.pi / h)[:, None]

    @property
    def dy(self):
        return np.pi * R * 1000 / self.shape[0]

    @property
    def dx(self):
        return (2 * np.pi * R * 1000 / self.shape[1]) * np.cos(self.latitude)

    @property
    def area(self):
        h, w = self.shape
        widths = (np.sin(self.latitude + np.pi / (2 * h)) -
                  np.sin(self.latitude - np.pi / (2 * h)))
        return np.broadcast_to(widths * (R * 1000) ** 2 * 2 * np.pi / w, self.shape)

    def sea(self, z):
        wet = components(z <= 0)
        weight = areas(wet, self.area)
        weight[0] = 0
        if not weight.max() > 0:
            raise ValueError("The terrain must contain a connected ocean")
        return wet == weight.argmax()


def east(x):
    return np.roll(x, -1, axis=1)


def west(x):
    return np.roll(x, 1, axis=1)


def north(x):
    return np.concatenate((x[:1], x[:-1]), axis=0)


def south(x):
    return np.concatenate((x[1:], x[-1:]), axis=0)


def divergence(e, s):
    north_face = north(s)
    north_face[0] = 0
    return e - west(e) + s - north_face


def face_transport(state, e, s):
    return divergence(np.where(e >= 0, e * state, e * east(state)),
                      np.where(s >= 0, s * state, s * south(state)))
