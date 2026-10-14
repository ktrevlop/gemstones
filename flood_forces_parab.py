# -*- coding: utf-8 -*-
"""
K. Trevlopoulos
June 2023

This script calculates the horizontal flood forces acting on the columns of a
building, with a parabolic profile of the flow velocity over the inundation
depth (Jalayer et al. 2016, https://doi.org/10.1016/j.engstruct.2015.10.007).

It is a drop-in replacement for flood_forces.py, which assumes a flow velocity
that is uniform over the inundation depth: to use it, replace
"import flood_forces" with "import flood_forces_parab as flood_forces" in
multi_part_time_hist.py.

"""

import numpy as np


def coord_plus_f(inund_h, flow_vel, rho_w, storey_heights, B=22.5):
    '''
    This function calculates the forces acting on the columns at a series of
    points, whose coordinates are also calculated.

    Input:
        - inund_h: the inundation depth (m)
        - flow_vel: the flow velocity at the water surface (m/s). The flow
            velocity at a height y is
            flow_vel * ( 2*(y/inund_h) - (y/inund_h)**2 )
        - rho_w: the specific weight of the water (kN/m^3).
            For sea water: rho_w = 1127.5*9.81*1e-3
        - storey_heights: a numpy array with the height of each storey (m)
        - B: the width of the building (m), used only for the drag
            coefficient

    Output:
        - force_y_coord: a numpy array with the coordinates of each force
        - total_forces: the forces per metre of building width (kN/m).
            Multiply by the width of influence of a column (m) to obtain
            the force acting on it (kN).

    Example:
        import numpy as np
        import flood_forces_parab
        floor_heights = np.array([4.5, 3.0, 3.0, 3.0])
        f_coord, f_floor = flood_forces_parab.coord_plus_f(5.0, 1.0, 10.0, floor_heights)

    '''



    # Factor accounting for suspended solids and other small objects
    k_s = 1.1


    #%% Calculations

    # The number of storeys
    n_storeys = storey_heights.shape[0]


    # The number of forces
    # 5 forces per column according to Baiguera et al. 2022
    # https://doi.org/10.1061/(ASCE)ST.1943-541X.0003256
    forces_per_column = int(5)
    n_forces = forces_per_column * n_storeys

    # The heights at which the horizontal forces are applied
    force_y_coord = np.zeros([n_forces,1])

    # Distances between the forces
    force_y_dist = np.zeros([n_forces,1])

    counter = 0
    for j in range(n_storeys):
        for k in range(5):
            force_y_dist[counter,0] = storey_heights[j]/5
            counter += 1
    force_y_coord[:,0] = np.cumsum(force_y_dist)

    #%% Hydrostatic forces

    rho = rho_w * k_s

    # Hydrostatic forces: the hydrostatic stress rho*(inund_h - y) is
    # integrated exactly over the wetted part of the tributary height of each
    # force. The tributary heights are bounded by the midpoints between the
    # forces; the first one starts at the base and the last one ends at the
    # top, so the sum of the forces is the total hydrostatic force
    # 0.5*rho*inund_h**2 (up to the height of the building).
    y = force_y_coord[:,0]
    trib_lower = np.concatenate( ([0.0], 0.5*(y[:-1] + y[1:])) )
    trib_upper = np.concatenate( (0.5*(y[:-1] + y[1:]), [y[-1]]) )
    # The wetted part of each tributary height
    wet_lower = np.minimum(trib_lower, inund_h)
    wet_upper = np.minimum(trib_upper, inund_h)
    hstatic_f = 0.5 * rho * ( (inund_h - wet_lower)**2 -\
                              (inund_h - wet_upper)**2 )
    hstatic_f = hstatic_f.reshape([n_forces,1])


    #%% Hydrodynamic drag

    I_tsu = 1.0
    C_cx = 0.7


    # Interpolation based on Table 1 in Baiguera et al. 2022
    def interp_C_d(building_width, inundation_depth):
        if building_width / inundation_depth < 12:
            C_d_coeff = 1.25
        elif building_width / inundation_depth < 16:
            C_d_coeff = 0.0125*building_width/inundation_depth + 1.1
        elif building_width / inundation_depth < 36:
            C_d_coeff = 0.01*building_width/inundation_depth + 1.14
        elif building_width / inundation_depth < 60:
            C_d_coeff = 0.010417*building_width/inundation_depth + 1.125
        elif building_width / inundation_depth < 100:
            C_d_coeff = 0.0125*building_width/inundation_depth + 1.675
        elif building_width / inundation_depth < 120:
            C_d_coeff = 0.01*building_width/inundation_depth + 0.8
        else:
            C_d_coeff = 2.0

        return C_d_coeff

    # Without inundation there is no drag (and B/inund_h is not defined)
    if inund_h > 0:
        C_d = interp_C_d(B, inund_h)
    else:
        C_d = 0.0


    # Hydrodynamic stress at the water surface, where the flow velocity is
    # flow_vel. The drag uses the mass density of the fluid (t/m^3), i.e., the
    # specific weight divided by the acceleration of gravity, so that the
    # stress is in kN/m^2
    g = 9.81
    hdyn_s_surface = 0.5 * (rho / g) * I_tsu * C_d * C_cx * (flow_vel**2)

    # Parabolic profile of the flow velocity (Jalayer et al. 2016):
    # v(y) = flow_vel * ( 2*eta - eta**2 ), with eta = y/inund_h.
    # The stress is proportional to v(y)**2, so it is integrated exactly over
    # the wetted part of the tributary height of each force:
    # integral of (2*eta - eta**2)**2 d(eta)
    #     = 4/3*eta**3 - eta**4 + 1/5*eta**5
    def integral_v2(eta):
        return 4/3*eta**3 - eta**4 + 0.2*eta**5

    # Hydrodynamic forces
    if inund_h > 0:
        hdyn_f = hdyn_s_surface * inund_h *\
            ( integral_v2(wet_upper/inund_h) - integral_v2(wet_lower/inund_h) )
    else:
        hdyn_f = np.zeros(n_forces)
    hdyn_f = hdyn_f.reshape([n_forces,1])



    #%% Total forces

    total_forces = hstatic_f + hdyn_f

    return force_y_coord, total_forces
