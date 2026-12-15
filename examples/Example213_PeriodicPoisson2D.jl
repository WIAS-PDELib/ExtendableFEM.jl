#=

# 213 : Periodic Poisson 2D with nonmatching grids
([source code](@__SOURCE_URL__))

Validation of the restriction based periodic boundary operator for a 2D Poisson problem
with nonmatching triangulations on the periodic pair of faces.

The unit square is meshed by two cell regions with individual area constraints
(`h_left` and `h_right`), which yields boundary node spacings `h_left` on the left face
and `h_right` on the right face. For `h_left != h_right` the periodic coupling matrix
becomes a genuine interpolation (non-square), and the scheme is a nonconforming
Galerkin approximation of the constraint set.

Two manufactured solutions (periodic in x, constant on top/bottom) allow exact error
measurement in L2 and H1 seminorm:
- testcase 1: u = 2y - 1 (linear, recovered exactly by P1)
- testcase 2: u = -cos(pi y) + sin(pi y) cos(2 pi x)

The error is collected on a sequence of uniformly refined grids (h_left, h_right halved
per level) to compute convergence rates. The periodic pair can be coupled by point
collocation (`periodic_coupling = :restriction`) or by the moment-conserving mortar
condition (`periodic_coupling = :mortar`, cf. `get_periodic_mortar_coupling_matrix`).
=#

module Example213_PeriodicPoisson2D

using ExtendableFEM
using ExtendableGrids
using SimplexGridFactory
using GridVisualize
using Triangulate
using UnicodePlots, Term
using StaticArrays
using LinearAlgebra
using Test #hide

## enumerate the boundary regions
const reg_left = 4
const reg_right = 2
const reg_default = 3
const reg_bottom = 5
const reg_top = 6

"""
    create_grid(; h_left, h_right)

Unit square with a vertical divider at x = 0.5 separating two cell regions.
The area constraints `h_left^2/2` and `h_right^2/2` enforce boundary node spacings
of order `h_left` on the left face and `h_right` on the right face.
"""
function create_grid(; h_left, h_right)
    builder = SimplexGridBuilder(; Generator = Triangulate)

    ## bottom points
    b1 = point!(builder, 0.0, 0.0)
    b2 = point!(builder, 0.5, 0.0)
    b3 = point!(builder, 1.0, 0.0)

    ## top points
    t1 = point!(builder, 0.0, 1.0)
    t2 = point!(builder, 0.5, 1.0)
    t3 = point!(builder, 1.0, 1.0)

    ## left face (periodic, master)
    facetregion!(builder, reg_left)
    facet!(builder, b1, t1)

    ## right face (periodic, coupled to left by translation x -> x + 1)
    facetregion!(builder, reg_right)
    facet!(builder, b3, t3)

    ## bottom face (Dirichlet)
    facetregion!(builder, reg_bottom)
    facet!(builder, b1, b2)
    facet!(builder, b2, b3)

    ## top face (Dirichlet)
    facetregion!(builder, reg_top)
    facet!(builder, t1, t2)
    facet!(builder, t2, t3)

    ## divider facet between the two cell regions
    facetregion!(builder, reg_default)
    facet!(builder, b2, t2)

    ## left cell region with mesh width h_left
    cellregion!(builder, 1)
    maxvolume!(builder, 0.5 * h_left^2)
    regionpoint!(builder, 0.25, 0.5)

    ## right cell region with mesh width h_right
    cellregion!(builder, 2)
    maxvolume!(builder, 0.5 * h_right^2)
    regionpoint!(builder, 0.75, 0.5)

    return simplexgrid(builder)
end

""" number of grid nodes on the boundary facets with the given region number """
function boundary_node_count(xgrid, region)
    bfaces = findall(==(region), xgrid[BFaceRegions])
    return length(unique!(sort!(vec(xgrid[BFaceNodes][:, bfaces]))))
end

function main(;
        Plotter = UnicodePlots,
        testcase = 2,
        order = 1,
        periodic_coupling = :restriction, # :none, :restriction (collocation), :mortar
        mortar_quadorder = nothing,
        nlevels = 4,
        h_left = 1.0e-1,
        h_right = 5.0e-2,
        kwargs...
    )

    @assert order in [1, 2] "Only order 1 and 2 are supported!"

    ## kernel for exact error calculation (target layout: [u; du/dx; du/dy])
    function exact_error!(result, u, qpinfo)
        x = qpinfo.x[1]
        y = qpinfo.x[2]
        if testcase == 1
            # exact solution here is u(x,y) = 2y - 1, grad(u) = (0, 2)
            result[1] = 2 * y - 1 - u[1]
            result[2] = -u[2]
            result[3] = 2 - u[3]
        elseif testcase == 2
            # exact solution here is u(x,y) = -cos(pi y) + sin(pi y) cos(2 pi x)
            # (periodic in x, u = -1 at y = 0, u = +1 at y = 1)
            s = sin(π * y)
            c = cos(π * y)
            sx = sin(2 * π * x)
            cx = cos(2 * π * x)
            result[1] = -c + s * cx - u[1]
            result[2] = -2 * π * s * sx - u[2]
            result[3] = π * s + π * c * cx - u[3]
        end
        result .^= 2
        return nothing
    end

    Results = zeros(Float64, nlevels, 2)
    NDofs = zeros(Int, nlevels)

    sol = nothing
    u = nothing
    for level in 1:nlevels
        ## generate grid and FESpace
        xgrid = create_grid(; h_left, h_right)
        n_left = boundary_node_count(xgrid, reg_left)
        n_right = boundary_node_count(xgrid, reg_right)
        @info "grid on level $level" h_left h_right n_left n_right matching = (n_left == n_right)

        FES = FESpace{order == 1 ? H1P1{1} : H1P2{1, 2}}(xgrid)

        ## problem description (recreated per level since restriction compression mutates PD per grid)
        PD = ProblemDescription("Periodic Poisson Problem 2D")
        u = Unknown("u"; name = "temperature")
        assign_unknown!(PD, u)

        assign_operator!(PD, BilinearOperator([grad(u)]; kwargs...))
        if testcase == 2
            # f = -Delta u = -pi^2 cos(pi y) + 5 pi^2 sin(pi y) cos(2 pi x)
            assign_operator!(PD, LinearOperator((result, qpinfo) -> (result[1] = -π^2 * (cos(π * qpinfo.x[2]) - 5 * sin(π * qpinfo.x[2]) * cos(2 * π * qpinfo.x[1]))), [id(u)]; bonus_quadorder = 5, kwargs...))
        end

        assign_restriction!(PD, BoundaryDataRestriction(u; value = -1, regions = [reg_bottom]))
        assign_restriction!(PD, BoundaryDataRestriction(u; value = +1, regions = [reg_top]))

        if periodic_coupling == :restriction
            ## assumes parallel hyperplanes coupled orthogonally, i.e. the translation x -> x + (1, 0)
            assign_restriction!(PD, CoupledDofsRestriction(u, reg_left, reg_right))
        elseif periodic_coupling == :mortar
            ## maps a point x on reg_right (x = 1) to the corresponding point y on reg_left (x = 0)
            function target2source!(y, x)
                y .= x
                y[1] = x[1] - 1
                return nothing
            end
            coupling_matrix = get_periodic_mortar_coupling_matrix(FES, reg_left, reg_right, target2source!; mortar_quadorder)
            assign_restriction!(PD, CoupledDofsRestriction(coupling_matrix; unknown = u))
        elseif periodic_coupling != :none
            error("unknown periodic_coupling option $(periodic_coupling)")
        end

        ## solve
        sol, SC = solve(PD, FES; return_config = true, kwargs...)
        # the (LM-scaled) residual grows with ndofs, hence the sqrt(eps) tolerance
        residual(SC) < 1.0e-8 || error("Residual is not zero: $(residual(SC))")

        ## compute L2 and H1 errors and save data
        ErrorIntegrator = ItemIntegrator(exact_error!, [id(u), grad(u)]; quadorder = 2 * order + 4, kwargs...)
        NDofs[level] = length(sol.entries)
        errors = evaluate(ErrorIntegrator, sol)
        Results[level, 1] = sqrt(sum(view(errors, 1, :)))
        Results[level, 2] = sqrt(sum(view(errors, 2, :)))

        ## uniform refinement: halve both mesh widths (mesh widths stay nonmatching)
        h_left /= 2
        h_right /= 2
    end

    ## print convergence history (in 2D the mesh size scales like ndofs^(-1/2))
    print_convergencehistory(NDofs, Results; X_to_h = X -> X .^ (-1 / 2), ylabels = ["|| u - u_h ||", "|| ∇(u - u_h) ||"], latex_mode = true)

    plt = plot([dofgrid(u), id(u)], sol; Plotter, width = 1200, height = 500)

    return Results, NDofs, plt
end

generateplots = ExtendableFEM.default_generateplots(Example213_PeriodicPoisson2D, "example213.png") #hide
function runtests()                                                                                          #hide
    ## linear solution is recovered exactly, also on nonmatching grids
    Results1, _, _ = main(testcase = 1, nlevels = 2)                                                         #hide
    @test Results1[end, 1] < 1.0e-12                                                                         #hide
    @test Results1[end, 2] < 1.0e-10                                                                         #hide

    ## nonmatching grids converge at optimal rates
    Results2, NDofs2, _ = main(testcase = 2, nlevels = 3, h_left = 1.5e-1, h_right = 0.75e-1)            #hide
    @test all(isfinite, Results2)                                                                          #hide
    @test log2(Results2[end - 1, 2] / Results2[end, 2]) > 0.9                                              #hide
    @test log2(Results2[end - 1, 1] / Results2[end, 1]) > 1.5                                              #hide

    ## mortar coupling: linear solution still recovered exactly, optimal rates for testcase 2
    ResultsM1, _, _ = main(testcase = 1, nlevels = 2, periodic_coupling = :mortar)                         #hide
    @test ResultsM1[end, 1] < 1.0e-12                                                                      #hide
    @test ResultsM1[end, 2] < 1.0e-10                                                                      #hide
    ResultsM2, _, _ = main(testcase = 2, nlevels = 3, h_left = 1.5e-1, h_right = 0.75e-1, periodic_coupling = :mortar) #hide
    @test all(isfinite, ResultsM2)                                                                         #hide
    @test log2(ResultsM2[end - 1, 2] / ResultsM2[end, 2]) > 0.9                                            #hide
    @test log2(ResultsM2[end - 1, 1] / ResultsM2[end, 1]) > 1.5                                            #hide

    return nothing                                                                                           #hide
end                                                                                                          #hide

end # module
