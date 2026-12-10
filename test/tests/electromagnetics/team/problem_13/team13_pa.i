# TEAM Problem 13: 3-D non-linear magnetostatic model, partially assembled
# ========================================================================
#
# A racetrack coil drives flux up a central steel plate, across a 0.5 mm air gap
# and back down two steel channels whose open sides face the plate. The steel is
# driven into saturation, so the reluctivity depends on the local flux density and
# the problem is non-linear. The benchmark and the results are documented in
# doc/content/problems/team_problem_13.md.
#
# The mesh is built directly from cubit journal in this directory. The B-H curve
# is tabulated inside team13_bh.csv, generated with bh_curve.py --csv. These should
# not be edited by hand. 
#
# Formulation
# -----------
# Magnetic vector potential, B = curl(A), in H(curl):
#
#   (nu(|curl A|) curl A, curl A') = (J_s, A')
#
# with the reluctivity nu = H(B)/B taken from the benchmark's B-H curve inside the
# steel and 1/mu0 elsewhere. J_s is the coil current, solved for by the sub-app
# team13_coil_source.i so that it is discretely divergence free; see there for why
# projecting the winding current directly is not good enough.
#
# Only the half of the model above z = 0 is meshed. Reflecting in that plane leaves
# the coil current unchanged, so B_z is even and B_x and B_y are odd there: the
# field is normal to the plane. That is the natural condition of this weak form,
# n x H = 0, so the symmetry plane is left free. The far-field faces carry
# n x A = 0, which is B.n = 0, holding the flux inside the box.
#
# The curl-curl operator has the gradients in its null space; the regularisation
# term in the Kernels block below removes them rather than the problem being gauged.
#
# Partial assembly
# ----------------
# This is team13.i with three changes, all fixed here rather than left to the
# command line: the hexahedral mesh team13_hex.e, the main solve assembled
# matrix-free (assembly_level = partial), and the steel's B-H curve given as a
# Hermite table law rather than as parsed expressions. Everything else that differs
# follows from them:
#
# * The table law, MFEMHermiteTableLawFunction, reads the knots that
#   "bh_curve.py --csv" writes to team13_bh.csv. Below 1.8 T it is the same cubic
#   Hermite curve through the same knots as the expressions in team13.i; above, it
#   samples Eq. (1) rather than inverting it, to 1e-5 relative. Unlike a parsed
#   expression it is evaluated inside the partially assembled kernels, on the
#   device if there is one, which is what makes partial assembly pay. It declares
#   B dnu/dB for the Jacobian itself, as steel_reluctivity_s_dk_ds.
# * With no assembled matrix, hypre's PCG and AMS have nothing to work on. The
#   linear solves use MFEM's CG instead, preconditioned by AMS on a low-order-refined
#   surrogate, curl(alpha curl u) + beta u, which MFEMLORHypreAMS assembles. alpha is
#   the steel law at the current iterate in the steel and 1/mu0 elsewhere; the
#   surrogate leaves out the B dnu/dB part of the Jacobian, which the CG iterations
#   make up for. It needs a hexahedral mesh and an H(curl) space with an IntegratedGLL
#   open basis. The sub-apps get the same basis, since the copy transfers move
#   degrees of freedom and only check that their numbers agree.
#

ampere_turns = 1000 # AT; the benchmark also specifies 3000 AT

# How the winding current is found before it is made divergence free. analytic
# writes it down, which is exact for this coil (team13_coil_winding_analytic.i);
# laplace finds its direction from the mesh by solving Laplace's equation in the
# coil, as a coil with no closed-form path would need (team13_coil_winding_laplace.i).
coil_winding = analytic

# Order of the H(curl) space the vector potential lives in. The scalar space takes
# the same order, since its gradients have to lie in the H(curl) one for the coil
# source and the null space to line up. B is a curl and so drops an order, which is
# what flux_order is for: the H(div) and L2 spaces carrying the derived fields.
# FIRST/CONSTANT and SECOND/FIRST are the two pairings that make sense.
fe_order = FIRST
flux_order = CONSTANT

# The hexahedral mesh team13_hex.jou writes, shared with the sub-apps. The
# low-order-refined preconditioner needs a tensor-product mesh, so the tetrahedral
# team13.e will not do here.
mesh_file = team13_hex.e

# Every measurement block is steel and has to appear here: the reluctivity and the
# non-linear curl-curl kernel are applied to steel_blocks, and a block left out of
# it gets no curl-curl term at all, which makes the field there diverge.
plate_blocks = 'PlateZ000 PlateZ010 PlateZ020 PlateZ030 PlateZ040 PlateZ050 PlateZ060'
flange_blocks = 'FlangeX002 FlangeX010 FlangeX020 FlangeX030 FlangeX040 FlangeX050
                 FlangeX060 FlangeX080 FlangeX100 FlangeX110 FlangeX122'
web_blocks = 'WebZ000 WebZ010 WebZ020 WebZ030 WebZ040 WebZ050 WebZ060'
steel_blocks = '${plate_blocks} ${flange_blocks} ${web_blocks} Channel'
free_space_blocks = 'Air Coil'

vacuum_permeability = '${fparse 4 * pi * 1e-7}' # H/m
vacuum_reluctivity = '${fparse 1.0 / vacuum_permeability}' # m/H

[Mesh]
  type = MFEMFileMesh
  file = ${mesh_file}
[]

[Problem]
  type = MFEMProblem
[]

[Functions]
  # The steel's reluctivity nu = H(B)/B, from the knot table "bh_curve.py --csv"
  # writes to team13_bh.csv from the 27 tabulated points of the benchmark and its
  # Eq. (1) above 1.8 T: a cubic Hermite curve through the knots, continued above the
  # last with slope 1/mu0, the fully saturated branch. Do not edit the table; rerun
  # "bh_curve.py --csv" instead. The object also declares steel_reluctivity_s_dk_ds,
  # B dnu/dB, for the Jacobian. Both are finite at B = 0 by construction, so unlike
  # the expressions in team13.i they need no switch-over there.
  [steel_reluctivity]
    type = MFEMHermiteTableLawFunction
    data_file = team13_bh.csv
    argument = a_field_curl_mag
  []
[]

[FunctorMaterials]
  [FreeSpace]
    type = MFEMGenericFunctorMaterial
    prop_names = reluctivity
    prop_values = ${vacuum_reluctivity}
    block = ${free_space_blocks}
  []
[]

[FESpaces]
  [HCurlFESpace]
    type = MFEMVectorFESpace
    fec_type = ND
    fec_order = ${fe_order}
    # The low-order-refined preconditioner requires these. At first order every open
    # basis gives the same space.
    closed_basis = GaussLobatto
    open_basis = IntegratedGLL
  []
  [H1FESpace]
    type = MFEMScalarFESpace
    fec_type = H1
    fec_order = ${fe_order}
  []
  [HDivFESpace]
    type = MFEMVectorFESpace
    fec_type = RT
    fec_order = ${flux_order}
  []
  [L2FESpace]
    type = MFEMScalarFESpace
    fec_type = L2
    fec_order = ${flux_order}
  []
[]

[Variables]
  [a_field]
    type = MFEMVariable
    fespace = HCurlFESpace
  []
[]

[AuxVariables]
  # The two pieces of the coil current, from the sub-app. The first is the specified
  # winding current, integrated over the coil alone; the second is the correction
  # that makes their sum divergence free, and acts over the whole domain.
  [applied_current]
    type = MFEMVariable
    fespace = HCurlFESpace
  []
  [correction_potential]
    type = MFEMVariable
    fespace = H1FESpace
  []
  [b_field]
    type = MFEMVariable
    fespace = HDivFESpace
  []
  # |B|, taken straight from the curl of the solution rather than from b_field so
  # that it does not carry the extra projection error.
  [b_magnitude]
    type = MFEMVariable
    fespace = L2FESpace
  []
  # The component of B through each measured section, which is what the benchmark's
  # search coils actually read. Each is B.n with n the direction the flux runs in
  # that part - down the plate, along the flange towards the plate, up the web - so
  # all of the reported values come out positive. Averaging |B| instead counts
  # transverse leakage that carries no flux through the section, which matters
  # wherever the flux is turning; see the documentation.
  [b_plate_axial]
    type = MFEMVariable
    fespace = L2FESpace
  []
  [b_flange_axial]
    type = MFEMVariable
    fespace = L2FESpace
  []
  [b_web_axial]
    type = MFEMVariable
    fespace = L2FESpace
  []
[]

[Kernels]
  # The curl-curl operator alone is singular: every gradient is in its null space,
  # so A is only determined up to one and the Newton iterates wander along it until
  # the curl is lost to cancellation. This term removes the null space rather than
  # gauging the problem. It is around six orders of magnitude below the curl-curl
  # term at the scale of this model, so it barely perturbs B: no reported flux
  # density moves by more than 2e-5 over 1 <= regularisation <= 1e3, or by more
  # than 2.4e-4 at 1e4.
  #
  # Because the source is divergence free, there is nothing in the right hand side
  # for this term to absorb, and it leaves no gradient behind in A: int|A|^2 comes
  # out at 2.92e-9 whatever the coefficient. With the analytic current projected
  # straight onto the mesh it is 5.50 and scales as 1/coefficient^2, which is what
  # an incompatible right hand side looks like.
  [regularisation]
    type = MFEMVectorFEMassKernel
    variable = a_field
    coefficient = 1e2
  []
  [curl_curl_free_space]
    type = MFEMCurlCurlKernel
    variable = a_field
    coefficient = reluctivity
    block = ${free_space_blocks}
  []
  [curl_curl_steel]
    type = MFEMNLCurlCurlKernel
    variable = a_field
    k_coefficient = steel_reluctivity
    curlu_dk_dcurlu_coefficient = steel_reluctivity_s_dk_ds
    block = ${steel_blocks}
  []
  [coil_current]
    type = MFEMMixedVectorMassKernel
    variable = a_field
    trial_variable = applied_current
    coefficient = 1.0
    block = 'Coil'
  []
  [coil_current_correction]
    type = MFEMMixedVectorGradientKernel
    variable = a_field
    trial_variable = correction_potential
    coefficient = -1.0
  []
[]

[BCs]
  [tangential_a_far_field]
    type = MFEMVectorTangentialDirichletBC
    variable = a_field
    vector_coefficient = '0 0 0'
    boundary = 'far_field'
  []
[]

[AuxKernels]
  [update_b_field]
    type = MFEMCurlAux
    variable = b_field
    source = a_field
  []
  [update_b_magnitude]
    type = MFEMScalarProjectionAux
    variable = b_magnitude
    coefficient = a_field_curl_mag
  []
  [update_b_plate_axial]
    type = MFEMInnerProductAux
    variable = b_plate_axial
    first_source_vec = a_field_curl
    second_source_vec = '0 0 -1'
  []
  [update_b_flange_axial]
    type = MFEMInnerProductAux
    variable = b_flange_axial
    first_source_vec = a_field_curl
    second_source_vec = '-1 0 0'
  []
  [update_b_web_axial]
    type = MFEMInnerProductAux
    variable = b_web_axial
    first_source_vec = a_field_curl
    second_source_vec = '0 0 1'
  []
[]

[Solvers]
  # AMS on the low-order-refined surrogate curl(alpha curl u) + beta u, rebuilt for
  # every Newton step. alpha is the steel law at the current iterate, evaluated on the
  # device inside the steel blocks, and the free-space reluctivity outside them; beta
  # matches the regularisation term.
  [ams]
    type = MFEMLORHypreAMS
    alpha_coefficient = steel_reluctivity
    alpha_outside = ${vacuum_reluctivity}
    beta_coefficient = 1e2
  []
  [pcg]
    type = MFEMCGSolver
    preconditioner = ams
    l_tol = 1e-10
    l_max_its = 500
    print_level = 0
  []
  [newton]
    type = MFEMNewtonNonlinearSolver
    max_its = 50
    abs_tol = 1e-8
    rel_tol = 1e-7
    print_level = 1
    # Backtracking keeps the update from overshooting the knee of the B-H curve,
    # where the reluctivity rises fifteenfold over a few tenths of a tesla. On this
    # mesh at 1000 AT it saves one iteration and changes nothing measurable, but
    # without it anything that resolves the knee more sharply - a finer mesh, second
    # order elements, or 3000 AT - stalls in a limit cycle at a relative residual of
    # 4e-3 to 2e-2 instead of converging.
    line_search = backtracking
  []
[]

[MultiApps]
  # The coil current has no dependence on the solution, so it is solved for once.
  [coil_source]
    type = FullSolveMultiApp
    input_files = team13_coil_source.i
    cli_args = 'ampere_turns=${ampere_turns};fe_order=${fe_order};coil_winding=${coil_winding};mesh_file=${mesh_file};open_basis=IntegratedGLL'
    execute_on = INITIAL
  []
[]

[Transfers]
  [from_coil_source]
    type = MultiAppMFEMCopyTransfer
    source_variables = 'applied_current correction_potential'
    variables = 'applied_current correction_potential'
    from_multi_app = coil_source
  []
[]

[Executioner]
  type = MFEMSteady
  device = cpu
  assembly_level = partial
[]

[Postprocessors]
  # Table 1 of the problem statement: the average flux density in the steel over
  # each of 25 sections. Every section has a block of its own in the mesh, centred
  # on it, and these are the average over that block of the component of B through
  # the section, which is the quantity the benchmark's search coils measured. Bands
  # 5 mm thick stand in for the plane sections the coils enclose; the bands at the
  # ends of a part are clipped and so one-sided, which is noted in the documentation
  # against the positions it affects.
  #
  # Positions 1 to 7, up the centre plate. Its blocks tile the plate in 10 mm
  # slabs rather than being 5 mm bands, since the stations are 10 mm apart.
  [PlateB000] # position 1, z = 0 mm
    type = MFEMElementAverageValue
    variable = b_plate_axial
    block = 'PlateZ000'
  []
  [PlateB010] # position 2, z = 10 mm
    type = MFEMElementAverageValue
    variable = b_plate_axial
    block = 'PlateZ010'
  []
  [PlateB020] # position 3, z = 20 mm
    type = MFEMElementAverageValue
    variable = b_plate_axial
    block = 'PlateZ020'
  []
  [PlateB030] # position 4, z = 30 mm
    type = MFEMElementAverageValue
    variable = b_plate_axial
    block = 'PlateZ030'
  []
  [PlateB040] # position 5, z = 40 mm
    type = MFEMElementAverageValue
    variable = b_plate_axial
    block = 'PlateZ040'
  []
  [PlateB050] # position 6, z = 50 mm
    type = MFEMElementAverageValue
    variable = b_plate_axial
    block = 'PlateZ050'
  []
  [PlateB060] # position 7, z = 60 mm
    type = MFEMElementAverageValue
    variable = b_plate_axial
    block = 'PlateZ060'
  []

  # Positions 8 to 18, along the top flange of the channel.
  [FlangeB002] # position 8, x = 2.1 mm
    type = MFEMElementAverageValue
    variable = b_flange_axial
    block = 'FlangeX002'
  []
  [FlangeB010] # position 9, x = 10 mm
    type = MFEMElementAverageValue
    variable = b_flange_axial
    block = 'FlangeX010'
  []
  [FlangeB020] # position 10, x = 20 mm
    type = MFEMElementAverageValue
    variable = b_flange_axial
    block = 'FlangeX020'
  []
  [FlangeB030] # position 11, x = 30 mm
    type = MFEMElementAverageValue
    variable = b_flange_axial
    block = 'FlangeX030'
  []
  [FlangeB040] # position 12, x = 40 mm
    type = MFEMElementAverageValue
    variable = b_flange_axial
    block = 'FlangeX040'
  []
  [FlangeB050] # position 13, x = 50 mm
    type = MFEMElementAverageValue
    variable = b_flange_axial
    block = 'FlangeX050'
  []
  [FlangeB060] # position 14, x = 60 mm
    type = MFEMElementAverageValue
    variable = b_flange_axial
    block = 'FlangeX060'
  []
  [FlangeB080] # position 15, x = 80 mm
    type = MFEMElementAverageValue
    variable = b_flange_axial
    block = 'FlangeX080'
  []
  [FlangeB100] # position 16, x = 100 mm
    type = MFEMElementAverageValue
    variable = b_flange_axial
    block = 'FlangeX100'
  []
  [FlangeB110] # position 17, x = 110 mm
    type = MFEMElementAverageValue
    variable = b_flange_axial
    block = 'FlangeX110'
  []
  [FlangeB122] # position 18, x = 122.1 mm
    type = MFEMElementAverageValue
    variable = b_flange_axial
    block = 'FlangeX122'
  []

  # Positions 19 to 25, down the web of the channel.
  [WebB060] # position 19, z = 60 mm
    type = MFEMElementAverageValue
    variable = b_web_axial
    block = 'WebZ060'
  []
  [WebB050] # position 20, z = 50 mm
    type = MFEMElementAverageValue
    variable = b_web_axial
    block = 'WebZ050'
  []
  [WebB040] # position 21, z = 40 mm
    type = MFEMElementAverageValue
    variable = b_web_axial
    block = 'WebZ040'
  []
  [WebB030] # position 22, z = 30 mm
    type = MFEMElementAverageValue
    variable = b_web_axial
    block = 'WebZ030'
  []
  [WebB020] # position 23, z = 20 mm
    type = MFEMElementAverageValue
    variable = b_web_axial
    block = 'WebZ020'
  []
  [WebB010] # position 24, z = 10 mm
    type = MFEMElementAverageValue
    variable = b_web_axial
    block = 'WebZ010'
  []
  [WebB000] # position 25, z = 0 mm
    type = MFEMElementAverageValue
    variable = b_web_axial
    block = 'WebZ000'
  []
[]

[VectorPostprocessors]
  # Table 2: the flux density in the air below the flange, along the line
  # y = 20 mm, z = 55 mm, at x = 10 to 110 mm. Positions 26 to 36.
  [air_line]
    type = MFEMScalarCoefficientPointValueSampler
    coefficient = a_field_curl_mag
    points = '0.010 0.020 0.055 0.020 0.020 0.055 0.030 0.020 0.055 0.040 0.020 0.055 0.050 0.020 0.055 0.060 0.020 0.055 0.070 0.020 0.055 0.080 0.020 0.055 0.090 0.020 0.055 0.100 0.020 0.055 0.110 0.020 0.055'
  []
  # Table 3: the four points recommended for comparison between methods. Points 1
  # and 3 sit in the steel, at the corner of the flange and inside the plate, and
  # points 2 and 4 in the gap and the plate respectively. Coordinates are the
  # problem statement's, in metres.
  [recommended_points]
    type = MFEMScalarCoefficientPointValueSampler
    coefficient = a_field_curl_mag
    points = '0.0022 0.0151 0.0601
              0.0020 0.0149 0.0509
              0.0015 0.0000 0.0550
              0.0015 0.0000 0.0250'
  []
[]

[Outputs]
  [ReportedPostprocessors]
    type = CSV
    file_base = OutputData/TEAM13PACSV
  []
  [ParaViewDataCollection]
    type = MFEMParaViewDataCollection
    file_base = OutputData/TEAM13PA
  []
[]
