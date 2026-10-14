# -*- coding: utf-8 -*-
"""
K. Trevlopoulos
October 2022

This file computes the response of a 2d reinforced concrete building model
under earthquake and flood loading.
"""

import openseespy.opensees as op
import numpy as np
import pandas as pd



def nl_thist_sim(disp_thist, motionDT, hyst_par, hyst_par_diag,\
                          flood_f='none', flood_f_coord='none',\
                              elements_for_flood_loads='none'):
    
    '''
    This function performs a non-linear time-history simulation.
    
    Input:
        - disp_thist: a pandas time-series for the displacement time-history
            of the ground motion with a fixed time-step
        - motionDT: the time-step of the ground motion time-history
        - hyst_par: a pandas dataframe containing the parameters for bilinear
            hysteretic models for the flexural behavior of the structural elements
            Example header of a csv file read into hyst_parameters:
            section_detail_name,element,section,s1p,e1p,s2p,e2p,s1n,e1n,s2n,e2n,pinchX,pinchY,damage1,damage2
            Col12,1,1,89.7,0.0046,93.3,0.023,-89.7,-0.0046,-93.3,-0.023,1,1,0,0
            Col12,1,2,89.7,0.0046,93.3,0.023,-89.7,-0.0046,-93.3,-0.023,1,1,0,0
            Col12,1,3,89.7,0.0046,93.3,0.023,-89.7,-0.0046,-93.3,-0.023,1,1,0,0
            Col12,1,4,89.7,0.0046,93.3,0.023,-89.7,-0.0046,-93.3,-0.023,1,1,0,0
            For more see:
            https://openseespydoc.readthedocs.io/en/latest/src/Hysteretic.html
        - hyst_par_diag: a pandas dataframe containing the parameters for bilinear
            hysteretic models for the axial behavior of the diagonal struts
            
    Output:
        - d_x, d_y: displacement time-histories in the x and y directions
        - a_x, a_y: acceleration time-histories in the x and y directions
        - f_sec, d_sec: forces and deformations at the sections of the elements
        - reac_x: base force reactions in the x directions
        - failed_step: the index of the time-step where the analysis did not
            converge (-1 if it converged at all the time-steps). The response
            from this time-step onwards is set to NaN.
        
    Example:
    import pandas as pd
    import CR_LFINF_CDM_11_HEX_2
    time_step = 0.005
    gm_path = './data_store/multi_part_gm/comp_thist_0.parquet'
    displacement_th = pd.read_parquet(gm_path)
    hyst_parameters = pd.read_csv('CR_LFINF_CDM_11_HEX_2_hysteretic_parameters.csv')
    hyst_parameters_diag = pd.read_csv('CR_LFINF_CDM_11_HEX_2_hyst_par_diag.csv')
    d_x, d_y, a_x, a_y, f_sec, d_sec, reac_x, failed_step =\
        CR_LFINF_CDM_11_HEX_2.nl_thist_sim( displacement_th, 0.005,
                    hyst_parameters, hyst_parameters_diag)
    
    
    '''
    
    
    #%% To avoid modifying the dataframes in the global variables
    
    hyst_par = hyst_par.copy(deep=True)
    hyst_par_diag = hyst_par_diag.copy(deep=True)
    
    disp_thist = disp_thist.copy(deep=True)
    
    # If there are flood loads
    if isinstance(flood_f, str)==0:
        flood_f = flood_f.copy(deep=True)
        flood_f_coord = flood_f_coord.copy(deep=True)
        elements_for_flood_loads = elements_for_flood_loads.copy(deep=True)
    
    # From dataframe to timeseries
    disp_thist = disp_thist.squeeze()
    
    
    
    # %% Basic definitions
    
    op.wipe()
    op.model('basic', '-ndm', 2, '-ndf', 3)
    
    
    # %% Masses and static loads
    
    # Point loads at beam-column joints due to column self weight
    # for a joint below a 30x30 column
    PCol30x30=(0.30**2)*25*3.0
    # for a joint below a 30x40 column
    PCol30x40=(0.30*0.40)*25*3.0
    
    # Floor masses excluding columns (t)
    Floor1Mass=45.27
    Floor2Mass=40.13
    
    # Total floor masses (t)
    Floor1MassTot=49.9
    Floor2MassTot=41.6
    
    FloorArea = 3.0 * 16.0
    
    # Beam distributed loads
    # 1st floor
    DistLoad1 = Floor1Mass*9.81 * 3.0/FloorArea
    # 2nd floor
    DistLoad2 = Floor2Mass*9.81 * 3.0/FloorArea
      
    # Concentrated masses at beam-column joints
    # 1st Floor
    Mass1 = Floor1MassTot * 3*(6.0/2) / FloorArea
    Mass2 = Floor1MassTot * 3*(6.0/2 + 4.0/2) / FloorArea
    # 2nd Floor
    Mass3 = Floor2MassTot * 3*(6.0/2) / FloorArea
    Mass4 = Floor2MassTot * 3*(6.0/2 + 4.0/2) / FloorArea
    
    
    # %% Nodes
    
    # The number of nodes
    n_nodes = 12
    
    # Nodes
    op.node(1,0.0,0.0)
    op.node(2,0.0,4.5)
    op.node(3,0.0,7.5)
    
    op.node(4,6.0,0.0)
    op.node(5,6.0,4.5)
    op.node(6,6.0,7.5)
    
    op.node(7,10.0,0.0)
    op.node(8,10.0,4.5)
    op.node(9,10.0,7.5)
    
    op.node(10,16.0,0.0)
    op.node(11,16.0,4.5)
    op.node(12,16.0,7.5)
    
    # Single point constraints -- Boundary Conditions
    # node DX DY RZ
    op.fix(1,1,1,1)
    op.fix(4,1,1,1)
    op.fix(7,1,1,1)
    op.fix(10,1,1,1)
    
    # Nodal masses
    # Outer Frame
    # node#, Mx My Mz, Mass=Weight/g, neglect rotational inertia at nodes
    op.mass(2,Mass1,Mass1,0.)
    op.mass(3,Mass3,Mass3,0.)
    
    op.mass(5,Mass2,Mass2,0.)
    op.mass(6,Mass4,Mass4,0.)
    
    op.mass(8,Mass2,Mass2,0.)
    op.mass(9,Mass4,Mass4,0.)
      
    op.mass(11,Mass1,Mass1,0.)
    op.mass(12,Mass3,Mass3,0.)
    
    
    # %% Define geometric transformation
    
    ColTransfTag=1
    BeamTransfTag=2
    op.geomTransf('Corotational', ColTransfTag)
    op.geomTransf('Linear', BeamTransfTag)
    
    
    # %% Materials - Hysteretic Parameters
    
    # The parameters for the hysteretic laws
    # Notes:
    # Columns are symmetrical
    # Beams have different top and bottom reinforcement
    # TOP reinforcement works in tension for NEGATIVE values of the moment
    
    n_sections = max( hyst_par['section'] )
    
    n_elements = max( hyst_par['element'] )
    
    # The number of diagonal struts
    n_diag = hyst_par_diag.shape[0]
    
    # Section tags
    hyst_par.insert(3, 'SecTag', range( 1, 1+hyst_par.shape[0]) )
    
    # MatTagFlex: material tags for flexural behavior.
    # Numbering level 1: element, level 2: section.
    hyst_par.insert(4, 'MatTagFlex', range( 1, 1+hyst_par.shape[0]) )
    # MatTagAxial: material tags for axial behavior.
    hyst_par.insert(5, 'MatTagAxial', hyst_par.shape[0]+hyst_par['element'] )
    
    
    # Material tags for the axial behavior of the diagonal struts
    last_MatTagAxial = max( hyst_par['MatTagAxial'] )
    hyst_par_diag.insert( 2, 'MatTagAxial',
                    range( last_MatTagAxial+1, last_MatTagAxial+n_diag+1 ) )
    
    # Section tags for the axial behavior of the diagonal struts
    hyst_par_diag.insert(2, 'SecTag',
              range( hyst_par.shape[0]+1,
                    hyst_par.shape[0] + hyst_par_diag.shape[0] + 1) )
    
    
    # Hysteretic materials for the beam-column elements
    for j in range(hyst_par.shape[0]):
        mat_tag = int( hyst_par.loc[ j, 'MatTagFlex'] )
        p1 = [ float( hyst_par.loc[ j, 's1p'] ),
                  float( hyst_par.loc[ j, 'e1p'] ) ]
        p2 = [ float( hyst_par.loc[ j, 's2p'] ),
                  float( hyst_par.loc[ j, 'e2p'] ) ]
        n1 = [ float( hyst_par.loc[ j, 's1n'] ),
                  float( hyst_par.loc[ j, 'e1n'] ) ]
        n2 = [ float( hyst_par.loc[ j, 's2n'] ),
                  float( hyst_par.loc[ j, 'e2n'] ) ]
        pinchX = float( hyst_par.loc[ j, 'pinchX'] )
        pinchY = float( hyst_par.loc[ j, 'pinchY'] )
        damage1 = float( hyst_par.loc[ j, 'damage1'] )
        damage2 = float( hyst_par.loc[ j, 'damage2'] )
        op.uniaxialMaterial('Hysteretic', mat_tag, *p1, *p2,\
            *n1, *n2, pinchX, pinchY, damage1, damage2)
    
    # Hysteretic materials for the diagonal struts
    for j in range(n_diag):
        mat_tag = int( hyst_par_diag.loc[ j, 'MatTagAxial'] )
        p1 = [ float( hyst_par_diag.loc[ j, 's1p'] ),
                  float( hyst_par_diag.loc[ j, 'e1p'] ) ]
        p2 = [ float( hyst_par_diag.loc[ j, 's2p'] ),
                  float( hyst_par_diag.loc[ j, 'e2p'] ) ]
        n1 = [ float( hyst_par_diag.loc[ j, 's1n'] ),
                  float( hyst_par_diag.loc[ j, 'e1n'] ) ]
        n2 = [ float( hyst_par_diag.loc[ j, 's2n'] ),
                  float( hyst_par_diag.loc[ j, 'e2n'] ) ]
        pinchX = float( hyst_par_diag.loc[ j, 'pinchX'] )
        pinchY = float( hyst_par_diag.loc[ j, 'pinchY'] )
        damage1 = float( hyst_par_diag.loc[ j, 'damage1'] )
        damage2 = float( hyst_par_diag.loc[ j, 'damage2'] )
        op.uniaxialMaterial('Hysteretic', mat_tag, *p1, *p2,\
            *n1, *n2, pinchX, pinchY, damage1, damage2)
    
     
    # %% Materials - Axial
    
    # These are not used as a material, they are axial-force-strain responses
    #  op.uniaxialMaterial('Elastic', matTag, EA)
    for j in range(1,n_elements+1):
        mat_tag = hyst_par.loc[ hyst_par['element']==j, 'MatTagAxial']
        mat_tag = int( mat_tag.values[0] )
        EA_value = 1e9
        op.uniaxialMaterial('Elastic', mat_tag, EA_value)
    
    
    # %% Combine axial and flexural behavior into one section
    
    # For beam-column elements
    # No P-M interaction here
    # op.section('Aggregator', SecTag, MatTagAxial, 'P', MatTagFlex, 'Mz')
    for j in range(hyst_par.shape[0]):
        sec_tag = int( hyst_par.loc[ j, 'SecTag'] )
        mat_tag_axial = int( hyst_par.loc[ j, 'MatTagAxial'] )
        mat_tag_flex = int( hyst_par.loc[ j, 'MatTagFlex'] )
        op.section('Aggregator', sec_tag, mat_tag_axial, 'P', mat_tag_flex, 'Mz')
    
    # For the diagonal struts
    # op.section('Aggregator', SecTag, MatTagAxial, 'P')
    for j in range(hyst_par_diag.shape[0]):
        sec_tag = int( hyst_par_diag.loc[ j, 'SecTag'] )
        mat_tag_axial = int( hyst_par_diag.loc[ j, 'MatTagAxial'] )
        op.section('Aggregator', sec_tag, mat_tag_axial, 'P')
    
    
    # %% Integration points along the beam-column elements
    
    # Locations and weights for the Gauss–Legendre quadrature rule
    int_locs = [0.04691, 0.23077, 0.5, 0.76923, 0.95309]
    int_wts = [0.11846, 0.23931, 0.28446, 0.23931, 0.11846]
    
    
    # beamIntegration('UserDefined', tag, N, *secTags, *locs, *wts)
    for j in range( n_elements ):
        int_tag = j+1
        element = j+1
        sec_tag_list = hyst_par.loc[
            hyst_par['element'] == element,'SecTag'].to_list()
        op.beamIntegration('UserDefined', int_tag, n_sections,\
            *sec_tag_list, *int_locs, *int_wts)
    
    
    # %% Structural elements
    
    # element('dispBeamColumn', eleTag, *eleNodes, transfTag, integrationTag)
    
    # Columns
    op.element('dispBeamColumn', 1, *[1,2], ColTransfTag, 1)
    op.element('dispBeamColumn', 2, *[2,3], ColTransfTag, 2)
    
    op.element('dispBeamColumn', 3, *[4,5], ColTransfTag, 3)
    op.element('dispBeamColumn', 4, *[5,6], ColTransfTag, 4)
    
    op.element('dispBeamColumn', 5, *[7,8], ColTransfTag, 5)
    op.element('dispBeamColumn', 6, *[8,9], ColTransfTag, 6)
    
    op.element('dispBeamColumn', 7, *[10,11], ColTransfTag, 7)
    op.element('dispBeamColumn', 8, *[11,12], ColTransfTag, 8)
    
    # Beams
    # Use prismatic beam elements for beams with reinforcement that changes along their length
    # element dispBeamColumn $eleTag $iNode $jNode $numIntgrPts -sections $secTag1 $secTag2 ... $transfTag <-mass $massDens> <-cMass> <-integration $intType>
    # "The default element is prismatic, i.e. the beam is represented by the section model identified by $secTag at each integration point"
    op.element('dispBeamColumn', 9, *[2,5], BeamTransfTag, 9)
    op.element('dispBeamColumn', 10, *[5,8], BeamTransfTag, 10)
    op.element('dispBeamColumn', 11, *[8,11], BeamTransfTag, 11)
    
    op.element('dispBeamColumn', 12, *[3,6], BeamTransfTag, 12)
    op.element('dispBeamColumn', 13, *[6,9], BeamTransfTag, 13)
    op.element('dispBeamColumn', 14, *[9,12], BeamTransfTag, 14)
    
    # Diagonal struts for the infills
    # op.element('TrussSection', eleTag, *eleNodes, secTag, <'-rho', rho>, <'-cMass', cFlag>, <'-doRayleigh', rFlag>)
    # Storey 1, bay 1
    op.element('TrussSection', 15, *[1,5], 71, '-doRayleigh', 1)
    op.element('TrussSection', 16, *[2,4], 72, '-doRayleigh', 1)
    # Storey 1, bay 2
    op.element('TrussSection', 17, *[4,8], 73, '-doRayleigh', 1)
    op.element('TrussSection', 18, *[5,7], 74, '-doRayleigh', 1)
    # Storey 1, bay 3
    op.element('TrussSection', 19, *[7,11], 75, '-doRayleigh', 1)
    op.element('TrussSection', 20, *[8,10], 76, '-doRayleigh', 1)
    # Storey 2, bay 1
    op.element('TrussSection', 21, *[2,6], 77, '-doRayleigh', 1)
    op.element('TrussSection', 22, *[3,5], 78, '-doRayleigh', 1)
    # Storey 2, bay 2
    op.element('TrussSection', 23, *[5,9], 79, '-doRayleigh', 1)
    op.element('TrussSection', 24, *[6,8], 80, '-doRayleigh', 1)
    # Storey 2, bay 3
    op.element('TrussSection', 25, *[8,12], 81, '-doRayleigh', 1)
    op.element('TrussSection', 26, *[9,11], 82, '-doRayleigh', 1)
    
    
    
    print("Model Built")



    # %% Static Loads
    
    print("Applying gravity loads...")
    
    # Gravity loads
    op.timeSeries('Linear', 1)
    op.pattern('Plain', 1, 1)
    
    
    # Distributed loads on beams
    # 1st floor
    op.eleLoad('-ele', *[9, 10, 11], '-type', '-beamUniform', -DistLoad1) 
    # 2nd floor
    op.eleLoad('-ele', *[12, 13, 14], '-type', '-beamUniform', -DistLoad2) 
    
    
    # Point loads on beam-column joints for column weight
    # outer frame
    op.load(2, *[0.0, -PCol30x30, 0.0])
    op.load(5, *[0.0, -PCol30x40, 0.0])
    op.load(8, *[0.0, -PCol30x40, 0.0])
    op.load(11, *[0.0, -PCol30x30, 0.0])
    
    
    
    # Gravity-analysis parameters -- load-controlled static analysis
    
    
    Tol=1.0e-8
    op.constraints('Plain')
    op.numberer('Plain')
    op.system('BandGeneral')
    op.test('NormDispIncr', Tol, 1000)
    # Newton's solution algorithm: updates tangent stiffness at every iteration
    op.algorithm('Newton')
    # apply gravity in 1000 steps
    NstepGravity=1000
    # first load increment;
    DGravity=1.0/NstepGravity
    # determine the next time step for an analysis
    # op.integrator('LoadControl', incr, numIter=1, minIncr=incr, maxIncr=incr)
    op.integrator('LoadControl', DGravity)
    # define type of analysis static or transient
    op.analysis('Static')
    # apply gravity
    # op.analyze(numIncr=1, dt=0.0, dtMin=0.0, dtMax=0.0, Jd=0)
    ok = op.analyze(NstepGravity)
    # The gravity analysis does not depend on the excitation, so a failure
    # here is an error in the model
    if ok != 0:
        op.wipe()
        raise RuntimeError('The gravity analysis did not converge.')
    
    # Maintain constant gravity loads and reset time to zero
    op.loadConst('-time', 0.0)
    
    op.remove('recorders')
    
    print("Static loads applied")



    # %% Dynamic Loads 
    
    
    
    # Analysis parameters
    op.wipeAnalysis()
    op.system('BandGeneral')
    op.constraints('Transformation')
    op.test('NormDispIncr', 1e-8, 1000, 10)
    op.algorithm('KrylovNewton')
    op.numberer('RCM')
    op.integrator('Newmark', 0.5, 0.25)
    op.analysis('Transient')
    
    
    # Define (Rayleigh) damping
    # D=$alphaM*M + $betaKcurr*Kcurrent + $betaKcomm*KlastCommit + $betaKinit*$Kinitial
    # M-prop. damping; D = alphaM*M
    alphaM=2.35619449;
    # K-proportional damping; +betaKcurr*KCurrent  
    betaKcurr=0.;
    # K-prop. damping parameter; +betaKcomm*KlastCommit
    betaKcomm=0.;
    # initial-stiffness proportional damping +betaKinit*Kini
    betaKinit=0.000795775
    op.rayleigh(alphaM, betaKcurr, betaKinit, betaKcomm)
    
    
    # Input motion
    
    # The number of time-steps in the input ground motion
    n_time_steps = len(disp_thist)
    time_vector = pd.Series( motionDT * np.arange(disp_thist.shape[0]) )
    time_vector=time_vector.squeeze()
    # From timeseries to list
    disp_thist=disp_thist.tolist()
    time_vector=time_vector.tolist()
    
    
    
    # op. pattern('MultipleSupport', patternTag)
    pattern_tag = 400
    op.pattern('MultipleSupport', pattern_tag)
    
    # The nodes where the ground motion is applied
    gm_nodes = [1, 4, 7, 10]
    # The number of these nodes
    n_gm_nodes = len(gm_nodes)  
    
    
    # Application of the ground motion excitation
    for j in range(n_gm_nodes):
        disp_series_tag = int( 600 + j+1 )
        op.timeSeries( 'Path', disp_series_tag, '-values', *disp_thist,
                      '-dt', motionDT, '-factor', 1.0, '-useLast')
        ground_motion_tag = int( 500 + j+1 )
        op.groundMotion(ground_motion_tag, 'Plain', '-disp', disp_series_tag)
        # op.imposedMotion(nodeTag, dof, gmTag)
        op.imposedMotion(int( gm_nodes[j] ), 1, ground_motion_tag)
        
        
  
    # The nodes for the base reaction
    df_col_names_4_reac = []
    for j in range(n_gm_nodes): df_col_names_4_reac.append('node_'+str(gm_nodes[j]))
    # Base node reactions
    reac_x = np.zeros([n_time_steps, n_gm_nodes])  
      
    
    
    # FLOOD LOADS
    # op.eleLoad('-ele', *eleTags, '-type', '-beamPoint', Py=0.0, xL)
    if isinstance(flood_f, str)==0:
        for j in range(flood_f.shape[1]):
            # The time series for a force in the flood loads
            flood_series_tag = int( 700 + j+1 )
            flood_f_thist = flood_f.iloc[:,j].values
            op.timeSeries( 'Path', flood_series_tag, '-values', *flood_f_thist,
                          '-dt', motionDT, '-factor', 1.0, '-useLast')
            flood_pattern_tag = int( 800 + j+1 )
            # op.pattern('Plain', patternTag, tsTag)
            op.pattern('Plain', flood_pattern_tag, flood_series_tag)
            for k in range(elements_for_flood_loads.shape[0]):
                y_m = flood_f_coord.loc[j,'y_m']
                y_lower = elements_for_flood_loads.loc[k,'y_lower']
                y_upper = elements_for_flood_loads.loc[k,'y_upper']
                element_length = y_upper-y_lower
                if y_m > y_lower and y_m <= y_upper:
                    xL = (y_m-y_lower) / element_length
                    # The flood forces are per metre of building width
                    # (kN/m), so they are multiplied by the width of
                    # influence of the column (m) to obtain the force (kN).
                    # Py is in the local y axis of the element. For a column
                    # from its lower to its upper node, the local y axis
                    # points in the negative global x direction, so Py is
                    # negative for the flood loads to act in the positive
                    # global x direction.
                    op.eleLoad('-ele', k+1, '-type', '-beamPoint',\
                        -float(elements_for_flood_loads.loc[k,'width_of_influence_m']),
                        float(xL))



    # The names for the columns of the dataframes for the results
    df_col_names_4_nodes = []
    for j in range(n_nodes): df_col_names_4_nodes.append('node_'+str(j+1))
    # The names for the columns of the dataframes for the element sections
    df_col_names_4_force_sec = []
    df_col_names_4_defor_sec = []
    for n in range(n_sections):
        for m in range(n_elements):
            # N and M for axial force and bending moment, respectively
            for j in ['N','M']:
                df_col_names_4_force_sec.append(
                    'ele_'+str(m+1)+'_sec_'+str(n+1)+'_'+j )
            for j in ['epsilon','phi']:
                df_col_names_4_defor_sec.append(
                    'ele_'+str(m+1)+'_sec_'+str(n+1)+'_'+j )
    
    
    # The displacements and the accelerations at the nodes
    disp_x = np.zeros([n_time_steps, n_nodes])
    disp_y = np.zeros([n_time_steps, n_nodes])
    acc_x = np.zeros([n_time_steps, n_nodes])
    acc_y = np.zeros([n_time_steps, n_nodes])
    # The forces and the deformations at the sections of the beam-column elements
    force_sec = np.zeros([n_time_steps, 2*n_elements, n_sections])
    defor_sec = np.zeros([n_time_steps, 2*n_elements, n_sections])
    # The index of the time-step where the analysis failed to converge
    # (-1 if the analysis converged at all the time-steps)
    failed_step = -1
    for j in range(n_time_steps):
        ok = op.analyze(1, motionDT)
        if ok != 0:
            # The state of the model is not valid after a failed step, so
            # the analysis stops, and the response from this time-step
            # onwards is set to NaN
            failed_step = j
            print('The analysis did not converge at time-step', j,
                  '(t =', j*motionDT, 's).')
            for arr in [disp_x, disp_y, acc_x, acc_y,
                        force_sec, defor_sec, reac_x]:
                arr[j:] = np.nan
            break
        for k in range(n_nodes):
            disp_x[j,k] = op.nodeDisp(k+1, 1)
            disp_y[j,k] = op.nodeDisp(k+1, 2)
            acc_x[j,k] = op.nodeAccel(k+1, 1)
            acc_y[j,k] = op.nodeAccel(k+1, 2)
        for m in range(n_elements):
            for n in range(n_sections):
                force_sec[j,m*2:(m+1)*2,n] = [op.sectionForce(m+1,n+1,1),
                                              op.sectionForce(m+1,n+1,2)]
                defor_sec[j,m*2:(m+1)*2,n] = [op.sectionDeformation(m+1,n+1,1),
                                              op.sectionDeformation(m+1,n+1,2)]
        # Get the base reactions
        op.reactions()
        for n in range(n_gm_nodes):
            # op.nodeResponse(nodeTag, dof, responseID)
            # The id of responses:
            #     Disp = 1
            #     Vel = 2
            #     Accel = 3
            #     IncrDisp = 4
            #     IncrDeltaDisp = 5
            #     Reaction = 6
            #     Unbalance = 7
            #     RayleighForces = 8
            reac_x[j,n] = op.nodeResponse(gm_nodes[n], 1, 6)
     
            
     
    disp_x = pd.DataFrame( disp_x, columns= df_col_names_4_nodes)
    disp_y = pd.DataFrame( disp_y, columns= df_col_names_4_nodes)
    acc_x = pd.DataFrame( acc_x, columns= df_col_names_4_nodes)
    acc_y = pd.DataFrame( acc_y, columns= df_col_names_4_nodes)
    force_sec = pd.DataFrame(
        force_sec.reshape( force_sec.shape[0],
                          np.int16(force_sec.size/force_sec.shape[0]),
                          order='F'), columns= df_col_names_4_force_sec)
    defor_sec = pd.DataFrame(
        defor_sec.reshape( defor_sec.shape[0],
                          np.int16(defor_sec.size/defor_sec.shape[0]),
                          order='F'), columns= df_col_names_4_defor_sec)
    
    reac_x = pd.DataFrame( reac_x, columns= df_col_names_4_reac)
    # The total base reaction
    reac_x['total_base_reaction'] = abs( reac_x.sum(axis=1, skipna=False) )
    
    
    
    print("Analysis complete.")
    
    # Clear the model
    op.wipe()

    
    #%% OUTPUT
    
    return disp_x, disp_y, acc_x, acc_y, force_sec, defor_sec, reac_x,\
        failed_step
