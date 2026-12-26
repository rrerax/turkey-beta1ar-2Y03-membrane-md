"""Regression for periodic contacts.

A hydrogen bond or water bridge that crosses the stored box boundary is counted
only when the orthorhombic minimum image is applied. The same geometry without
that image must be missed. A pair that is far under the minimum image must stay
off, and a pair already inside one image must be counted either way.

    python test_periodic_boundary.py
"""

from __future__ import annotations

import numpy as np

import analyze_contacts as contacts


def _box(length=10.0):
    return np.array([[length, length, length]])


def test_wrapped_hydrogen_bond_needs_minimum_image():
    xyz = np.zeros((1, 3, 3))
    xyz[0, 0] = (0.20, 0.0, 0.0)
    xyz[0, 1] = (0.10, 0.0, 0.0)
    xyz[0, 2] = (9.90, 0.0, 0.0)
    assert contacts.hbond_frames(xyz, 0, [1], [2], _box())[0]
    assert not contacts.hbond_frames(xyz, 0, [1], [2])[0]


def test_distant_pair_is_not_a_hydrogen_bond():
    xyz = np.zeros((1, 3, 3))
    xyz[0, 0] = (0.20, 0.0, 0.0)
    xyz[0, 1] = (0.10, 0.0, 0.0)
    xyz[0, 2] = (5.00, 0.0, 0.0)
    assert not contacts.hbond_frames(xyz, 0, [1], [2], _box())[0]


def test_local_hydrogen_bond_is_counted_either_way():
    xyz = np.zeros((1, 3, 3))
    xyz[0, 0] = (0.30, 0.0, 0.0)
    xyz[0, 1] = (0.20, 0.0, 0.0)
    xyz[0, 2] = (0.00, 0.0, 0.0)
    assert contacts.hbond_frames(xyz, 0, [1], [2], _box())[0]
    assert contacts.hbond_frames(xyz, 0, [1], [2])[0]


def test_wrapped_water_bridge_needs_minimum_image():
    xyz = np.zeros((1, 3, 3))
    xyz[0, 0] = (0.20, 0.0, 0.0)
    xyz[0, 1] = (9.95, 0.0, 0.0)
    xyz[0, 2] = (0.10, 0.0, 0.0)
    assert contacts.water_frames(xyz, [1], 0, [2], _box())[0]
    assert not contacts.water_frames(xyz, [1], 0, [2])[0]


def test_water_close_to_the_ligand_but_not_the_acceptor_is_rejected():
    xyz = np.zeros((1, 3, 3))
    xyz[0, 0] = (1.00, 0.0, 0.0)
    xyz[0, 1] = (1.20, 0.0, 0.0)
    xyz[0, 2] = (3.00, 0.0, 0.0)
    assert not contacts.water_frames(xyz, [1], 0, [2], _box())[0]


if __name__ == "__main__":
    test_wrapped_hydrogen_bond_needs_minimum_image()
    test_distant_pair_is_not_a_hydrogen_bond()
    test_local_hydrogen_bond_is_counted_either_way()
    test_wrapped_water_bridge_needs_minimum_image()
    test_water_close_to_the_ligand_but_not_the_acceptor_is_rejected()
    print("periodic boundary regression passed")
