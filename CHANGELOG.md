# CHANGES


## v1.14.0

### Added
  - new function `get_periodic_mortar_coupling_matrix` for periodic coupling of non-matching boundaries via a mortar condition: the moments of the jump across the interface are preserved against the piecewise polynomial trace space (H1P1/H1P2) of the same order as the FE space on the mortar side (implemented by replacing the nodal interpolator of an `ON_BFACES` space with a moment-based `MortarPqInterpolator`); usable as a drop-in replacement for `get_periodic_coupling_matrix` with `CoupledDofsRestriction`/`CombineDofs`, see the new `:mortar` variant in `Example312_PeriodicElasticity3D`
  - new function `get_periodic_dualmortar_coupling_matrix`: sparse dual variant of the above for H1P1 spaces on 2D grids, where the moment conditions are tested against the compactly supported L2-dual basis `(2*lambda_j - lambda_n)/h_E` of the P1 trace space, so the coupling coefficients are patch-local integrals and no global mass matrix system is solved; see the new `:dualmortar` variant in `Example213_PeriodicPoisson2D`
  - new example `Example255_AdaptiveStokesProblem`: adaptive Stokes flow on an L-shaped domain with Bernardi-Raugel velocity / piecewise constant pressure, comparing a pressure-robust (reconstructed) load term and error estimator against their non-reconstructed counterparts
  - `ItemIntegrator` can now be constructed without operator arguments (`ItemIntegrator(kernel!; resultdim = ..., quadorder = ...)`) for kernels that are fully defined in terms of `qpinfo`. Since nothing can be inferred in this case, `resultdim` and `quadorder` must be given explicitly, and the assembly grid is taken from the solution passed to `evaluate`/`evaluate!`
  - new example `Example261_AxisymmetricStokesReconstruction`: axisymmetric Stokes flow comparing weighted RT0/BDM1 reconstruction operators of the load term against a standard Galerkin discretization


## v1.13.3

### Added
  - new kwarg `interpolation_eps` for `get_periodic_coupling_matrix` to control the tolerance of the interpolation evaluation points on the target boundary


## v1.13.2

### Fixed
  - removed added break before solve in subproblems of iterate_until_stationarity from 1.13.1 as this might lead to
    pre-mature break in coupled subproblems (when small changes in one problem cause large changes in others), no
    the break only occurs when there is only one subproblem


## v1.13.1

### Added
  - `CoupledDofsRestriction` now accepts `target2source!` and `post_mutation!` callbacks for arbitrary mutation operators (e.g. for periodic Stokes/Navier--Stokes with flipped velocity components)
  - new example `Example266_PeriodicStokes` (periodic incompressible Navier--Stokes )
  - new regression test in `Example225_ObstacleProblem` that `iterate_until_stationarity` arrives at the same solution as `solve` for a single subproblem

### Changed
  - `iterate_until_stationarity` iterates each subproblem up to its own `maxiterations` within one outer iteration (before, each subproblem was solved exactly once per outer iteration); for a single subproblem the inner iterations already stop when its `target_residual` is reached

### Fixed
  - piecewise = false argument for ItemIntegratorDG does not crash in evaluation anymore


## v1.12.0

### Changed
  - updated compats


## v1.11.0

### Changed
  - `UnicodePlots` is now the default Plotter in most 1d and 2d examples
  - functions for plotting of FEVectorBlocks moved to ExtendableFEMBase#v1.6 

### Added
  - manual assembly! calls for LinearOperatorFromVector and LinearOperatorFromMatrix


## v1.10.5

### Fixed
  - linear and nonlinear residuals in solve_until_stationarity are saved in SolverConfiguration.statistics


## v1.10.4

### Fixed
  - assembly of CombineDofs operator now much faster


## v1.10.3

### Fixed
  - Restriction now also work for problems with more than one unknown

### Added
  - Restrictions are listed in show of ProblemDescription
  - CompressedRestriction has (empty) assemble! function to prevent crash in some cases
  - improved show of Unknowns
  
## v1.10.0

### Changed
  - `SolverConfiguration` has no `LP` property any more: everything is available via the `linsolver`.
  - `initialize_linear_solver` is slightly changed and called much later in `solve`.

## v1.9.1

### Fixed
  - The linear residual takes also Lagrange multipliers and Lagrange restrictions into account.
  - The nonlinear residual takes also Lagrange multipliers and Lagrange restrictions into account.

### Added
  - The compressed restrictions are now stored in a `CompressedRestriction`; for internal use only
  - Each restriction stores the current Lagrange multipliers `:multipliers` vector in their parameters.

## v1.9.0

### Added
  - It is now possible to create a `CoupledDofsRestriction(unknown, source_region, target_region)` only from abstract data without knowledge of the grid or the FES.
    It is assumed that the coupling is given between the source and target region and that these regions are parallel hyperplanes.
  - New `SolverConfig` key word argument `:compress_restrictions` (default = `true`) to call a QR decomposition on all restriction matrices to eliminate linearly dependent columns.
  - New example `Example313_PeriodicPoisson` to cover corner cases of multiple restrictions at once.

## v1.8.0

### Added
  - new operator streamlines that can be used in the plotfunction to trigger GridVisualize.streamplot, now used in Example252
  - new Example295 on a sliding droplet

## v1.7.2

### Fixed
  - fixed control flow and nonlinear residual computation in presence of restrictions

## v1.7.1

### Fixed
  - fixed type issues in LinearOperator and ItemIntegrator
  - fixed region awareness and output array sizing for boundary entities in ItemIntegratorDG

## v1.7.0

### Added
  - new parameter `autodiff_backend` for NonlinearOperator to change differentiation backend

### Changed
  - sparsity patterns of local jacobians are now resolved by SparseConnectivityTracer
  - local jacobians are now prepared by DifferentiationInterface


## v1.6.0 November 18, 2025

### Added

  - `CoupledDofsRestriction` accepts now an array of multiple coupling matrices.

### Fixed

  - Periodic coupling with multiple redundant coupling matrices are now reduced to full rank to make the system uniquely solvable.

## v1.5.0 September 15, 2025

### Added

  - `compute_periodic_coupling_matrix` can be computed thread parallel
  - new "Restriction" objects using Lagrange multipliers internally
  - user can apply linear `LinearFunctionalRestriction`, `ZeroMeanValueRestriction`, `MassRestriction`, `CoupledDofsRestriction` or `BoundaryDataRestriction` to the `ProblemDescription` by `apply_restriction!()`
  - Incorporated new restriction objects in examples 201, 252, 312 and 212.

## v1.4.0 July 23, 2025

### Changed
  - improved docstrings, documentation
  - improved print_convergencehistory and show functions

## v1.3.0 June 17, 2025

### Added
  - `plot` and `scalarplot!` for broken FE Spaces are now plotted discontinuously to avoid averaging of values at the grid nodes.
     This can be disabled by passing the kwarg `average_broken_plots = true` to the `plot` call.
  - new `id(u, c)` operator for the component `c` of a FE function `u` wrapping `IdentityComponent{c}` from ExtendableFEMBase

## v1.2.0 June 4, 2025

### Changed
  - TimerOutputs for measuring/storing/showing runtime and allocations in solve, now also for separate operators
  - Coupling matrix result of `compute_periodic_coupling_matrix` is no longer transposed
  - rewrote internals of `CombineDofs` `apply_penalty` method to speed up the assembly

### Fixed
  - HomogeneousData/InterpolateBoundaryData operator fix when system matrix is of type GenericMTExtendableSparseMatrixCSC

## v1.1.1 April 29, 2025

### Fixed
  - FixDofs operator does not crash when system matrix is of type GenericMTExtendableSparseMatrixCSC

## v1.1.0 April 17, 2025

### Changed
  - `get_periodic_coupling_matrix` with grid argument now deprecated

### Fixed
  - assembly times and allocations from solver times are now correctly measured

## v1.0.1 April 16, 2025

### Fixed

  - `assemble!` of (args-dependent) BilinearOperatorDG now works

## v1.0.0 April 14, 2025

### Added

  - new example on coupled Stokes-Darcy (Example264)

### Changed

  - example `Example301` now also demonstrates a nonlinear problem solved by an iterative linear solver
    with preconditioning.

  - `solve` uses now the residual equation for the linear systems
  - facelift `Example250`.

### Fixed

  - some bugfixes concerning finite elements on subregions and BilinearOperatorDG, related to issue #43

## v0.9.0 March 22, 2025

### Added

  - tests for explicit imports and undocumented names
  - Runic.jl code formatting
  - new operators `symgrad_Voigt` and `εV` for symmetric gradients in Voigt notation
  - new periodic boundary matrix assembler `get_periodic_coupling_matrix`
  - new `CombineDofs` operator accepting a periodic `coupling_matrix`

## v0.8 November 1, 2024
  - started changelog
  - first registered version since repository move (fixed some URL links in the doc and readme)
  - allow function-like kernel also in LinearOperator and BilinearOperator (thanks to @pjaap)

## October 28, 2024

Moved repository from https://github.com/chmerdon/ExtendableFEM.jl to https://github.com/WIAS-PDELib/ExtendableFEM.jl.
[WIAS-PDELib](https://github.com/WIAS-PDELib/) is a github organization created to collectively manage the Julia packages developed under
the lead of the [WIAS Numerical Mathematics and Scientific Computing](https://wias-berlin.de/research/rgs/fg3)  research group.
According to the [github docs on repository transfer](https://docs.github.com/en/repositories/creating-and-managing-repositories/transferring-a-repository#whats-transferred-with-a-repository),
all links to the previous repository location are automatically redirected to the new location, and all relationships with forks stay intact.
