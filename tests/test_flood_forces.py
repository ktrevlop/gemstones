# -*- coding: utf-8 -*-
"""
Unit tests for flood_forces.coord_plus_f

The forces computed by the code are compared with hand calculations of the
resultants (per metre of building width):
    - hydrostatic, inundation depth h below the roof: 0.5*gamma*k*h**2
    - hydrostatic, h above the roof (building height H):
      gamma*k*(h*H - H**2/2), i.e., the pressure is applied up to the roof
    - hydrodynamic drag: 0.5*(gamma*k/g)*I*C_d*C_cx*u**2*min(h, H)
with gamma = 10 kN/m^3 (as in multi_part_time_hist.py), k = 1.1, I = 1.0,
C_cx = 0.7, g = 9.81 m/s^2 and C_d from B/h with B = 22.5 m.

Run from the repository folder:
    python -m unittest discover -s tests
"""

import os
import sys
import unittest
import numpy as np

# The modules of the repository are in the parent folder of this file
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import flood_forces


# Parameters of the building model CR_LFINF_CDM_11_HEX_2
storey_heights = np.array([4.5, 3.0])
building_height = 7.5
# Specific weight of the water (kN/m^3), as in multi_part_time_hist.py
gamma_w = 10.0
# Factor for suspended solids, tsunami importance factor and proportion
# closure coefficient, as in flood_forces.py
k_s = 1.1
I_tsu = 1.0
C_cx = 0.7
g = 9.81


def hydrostatic_resultant(h):
    '''Hand calculation of the hydrostatic resultant (kN/m).'''
    if h <= building_height:
        return 0.5 * gamma_w * k_s * h**2
    return gamma_w * k_s * ( h*building_height - 0.5*building_height**2 )


def drag_resultant(h, u, C_d):
    '''Hand calculation of the drag resultant (kN/m).'''
    return 0.5 * (gamma_w*k_s/g) * I_tsu * C_d * C_cx * u**2 *\
        min(h, building_height)


class TestFloodForces(unittest.TestCase):

    def test_coordinates(self):
        # 5 points per storey, equally spaced, the last one at the roof
        f_coord, f_flood = flood_forces.coord_plus_f(5.0, 1.0, gamma_w,
                                                     storey_heights)
        self.assertEqual(f_coord.shape, (10, 1))
        self.assertEqual(f_flood.shape, (10, 1))
        np.testing.assert_allclose(f_coord[:5, 0], [0.9, 1.8, 2.7, 3.6, 4.5])
        np.testing.assert_allclose(f_coord[5:, 0], [5.1, 5.7, 6.3, 6.9, 7.5])

    def test_hydrostatic_resultant(self):
        # Without flow velocity there is only the hydrostatic force.
        # h = 7 m: 0.5*10*1.1*7**2 = 269.5 kN/m (808.5 kN for a column with
        # a width of influence of 3 m)
        for h in [1.0, 3.0, 4.5, 7.0]:
            f_coord, f_flood = flood_forces.coord_plus_f(h, 0.0, gamma_w,
                                                         storey_heights)
            self.assertAlmostEqual(f_flood.sum(), hydrostatic_resultant(h),
                                   places=9)
        f_coord, f_flood = flood_forces.coord_plus_f(7.0, 0.0, gamma_w,
                                                     storey_heights)
        self.assertAlmostEqual(f_flood.sum(), 269.5, places=9)

    def test_depth_above_the_roof(self):
        # h = 10 m > 7.5 m: the pressure is applied up to the roof,
        # 10*1.1*(10*7.5 - 7.5**2/2) = 515.625 kN/m
        f_coord, f_flood = flood_forces.coord_plus_f(10.0, 0.0, gamma_w,
                                                     storey_heights)
        self.assertAlmostEqual(f_flood.sum(), 515.625, places=9)
        self.assertAlmostEqual(f_flood.sum(), hydrostatic_resultant(10.0),
                               places=9)
        # All the points are wet, so all the forces are positive
        self.assertTrue( (f_flood > 0).all() )

    def test_dry_points(self):
        # h = 3 m: the points above the inundation depth (and above the
        # midpoint to the next point) receive no force
        f_coord, f_flood = flood_forces.coord_plus_f(3.0, 2.0, gamma_w,
                                                     storey_heights)
        self.assertTrue( (f_flood[f_coord[:,0] > 3.0 + 0.45] == 0).all() )

    def test_drag_resultant(self):
        # h = 7 m: B/h = 3.2 < 12, so C_d = 1.25;
        # u = 2 m/s: 0.5*(11/9.81)*1.0*1.25*0.7*2**2*7 = 13.736 kN/m
        h, u = 7.0, 2.0
        f_coord, f_static = flood_forces.coord_plus_f(h, 0.0, gamma_w,
                                                      storey_heights)
        f_coord, f_total = flood_forces.coord_plus_f(h, u, gamma_w,
                                                     storey_heights)
        drag = f_total.sum() - f_static.sum()
        self.assertAlmostEqual(drag, drag_resultant(h, u, 1.25), places=9)
        self.assertAlmostEqual(drag, 13.7360, places=4)

    def test_drag_coefficient_interpolation(self):
        # h = 1 m: B/h = 22.5, so C_d = 0.01*22.5 + 1.14 = 1.365
        h, u = 1.0, 4.0
        f_coord, f_static = flood_forces.coord_plus_f(h, 0.0, gamma_w,
                                                      storey_heights)
        f_coord, f_total = flood_forces.coord_plus_f(h, u, gamma_w,
                                                     storey_heights)
        self.assertAlmostEqual(f_total.sum() - f_static.sum(),
                               drag_resultant(h, u, 1.365), places=9)

    def test_no_inundation(self):
        # h = 0: no forces (and no division by zero in B/h)
        f_coord, f_flood = flood_forces.coord_plus_f(0.0, 3.0, gamma_w,
                                                     storey_heights)
        self.assertEqual(np.abs(f_flood).sum(), 0.0)


if __name__ == '__main__':
    unittest.main()
