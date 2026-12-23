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
collocation (`periodic_coupling = :restriction`), by the moment-conserving mortar
condition (`periodic_coupling = :mortar`, cf. `get_periodic_mortar_coupling_matrix`)
or by its sparse dual variant (`periodic_coupling = :dualmortar`, cf.
`get_periodic_dualmortar_coupling_matrix`).

By default `create_grid` uses Triangulate, which tends to produce dyadic boundary
vertices on both sides (one trace mesh is often nested in the other, making all
three coupling matrices coincide). The keyword `mesh_family = :nonnested` switches
to `create_non_nested_grid`, which prescribes coprime numbers of uniform boundary
segments on the two sides (e.g. 7 and 5, doubled per level) and thus produces
genuinely non-nested trace meshes. `compare_couplings` runs all available coupling
variants on the same mesh sequence (the dual mortar is restricted to P1).

`mortar_edge_functionals` evaluates the exact mortar jump moments
``\int_{\Gamma} \mu_a (u_{\mathrm{from}}\circ T - u_{\mathrm{to}})\,ds``
against the P1 trace basis `\mu_a` on the target boundary. They are an interface
consistency error metric for any coupling matrix (e.g. collocation), and evaluating
them against the cell quadrature used in the mortar assembly checks whether that
quadrature is exact on non-nested traces. `mortar_edge_functional_diagnostics`
combines both evaluations for the three couplings on one mesh.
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

"""
    create_non_nested_grid(; n_left, n_right, maxvolume = 1 / n_right^2)

Unit square with a vertical divider at x = 0.5 and explicitly prescribed uniform
boundary vertices: `n_left` segments on the left periodic face and `n_right`
segments on the right periodic face. Choosing coprime segment counts (or counts
without a common dyadic refinement, e.g. 7 and 5 doubled per level) yields boundary
trace meshes that are not nested. The default `maxvolume` keeps the prescribed
boundary segments intact while refining the interior.
"""
function create_non_nested_grid(; n_left, n_right, maxvolume = 1 / n_right^2)
    builder = SimplexGridBuilder(; Generator = Triangulate)

    left_ys = collect(range(0.0, 1.0; length = n_left + 1))
    right_ys = collect(range(0.0, 1.0; length = n_right + 1))
    left_pts = [point!(builder, 0.0, y) for y in left_ys]
    right_pts = [point!(builder, 1.0, y) for y in right_ys]

    facetregion!(builder, reg_left)
    for i in 1:n_left
        facet!(builder, left_pts[i], left_pts[i + 1])
    end
    facetregion!(builder, reg_right)
    for j in 1:n_right
        facet!(builder, right_pts[j], right_pts[j + 1])
    end

    b2 = point!(builder, 0.5, 0.0)
    t2 = point!(builder, 0.5, 1.0)
    facetregion!(builder, reg_bottom)
    facet!(builder, left_pts[1], b2)
    facet!(builder, b2, right_pts[1])
    facetregion!(builder, reg_top)
    facet!(builder, left_pts[end], t2)
    facet!(builder, t2, right_pts[end])

    ## divider facet between the two cell regions
    facetregion!(builder, reg_default)
    facet!(builder, b2, t2)

    cellregion!(builder, 1)
    regionpoint!(builder, 0.25, 0.5)
    maxvolume!(builder, maxvolume)
    cellregion!(builder, 2)
    regionpoint!(builder, 0.75, 0.5)
    maxvolume!(builder, maxvolume)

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
        periodic_coupling = :restriction, # :none, :restriction (collocation), :mortar, :dualmortar
        mortar_quadorder = nothing,
        mesh_family = :default, # :default (Triangulate, typically nested dyadic traces), :nonnested
        nlevels = 4,
        h_left = 1.0e-1,
        h_right = 5.0e-2,
        n_left = 7,
        n_right = 5,
        kwargs...
    )

    @assert order in [1, 2] "Only order 1 and 2 are supported!"
    @assert mesh_family in (:default, :nonnested) "mesh_family has to be :default or :nonnested"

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
        if mesh_family == :default
            xgrid = create_grid(; h_left, h_right)
        else
            xgrid = create_non_nested_grid(; n_left = n_left * 2^(level - 1), n_right = n_right * 2^(level - 1))
        end
        bd_left = boundary_node_count(xgrid, reg_left)
        bd_right = boundary_node_count(xgrid, reg_right)
        @info "grid on level $level" mesh_family h_left h_right bd_left bd_right matching = (bd_left == bd_right)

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

        ## maps a point x on reg_right (x = 1) to the corresponding point y on reg_left (x = 0)
        function target2source!(y, x)
            y .= x
            y[1] = x[1] - 1
            return nothing
        end

        if periodic_coupling == :restriction
            ## assumes parallel hyperplanes coupled orthogonally, i.e. the translation x -> x + (1, 0)
            assign_restriction!(PD, CoupledDofsRestriction(u, reg_left, reg_right))
        elseif periodic_coupling == :mortar
            coupling_matrix = get_periodic_mortar_coupling_matrix(FES, reg_left, reg_right, target2source!; mortar_quadorder)
            assign_restriction!(PD, CoupledDofsRestriction(coupling_matrix; unknown = u))
        elseif periodic_coupling == :dualmortar
            coupling_matrix = get_periodic_dualmortar_coupling_matrix(FES, reg_left, reg_right, target2source!)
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

"""
    compare_couplings(; order = 1, mesh_family = :nonnested, Plotter = nothing, kwargs...)

Run `main` for all available periodic coupling variants on the same mesh sequence
and parameters. Returns a dictionary mapping `:restriction`, `:mortar` and (for
`order = 1`) `:dualmortar` to named tuples `(Results = ..., NDofs = ...)`.
"""
function compare_couplings(;
        order = 1,
        mesh_family = :nonnested,
        Plotter = nothing,
        kwargs...
    )
    couplings = order == 1 ? (:restriction, :mortar, :dualmortar) : (:restriction, :mortar)
    results = Dict{Symbol, Any}()
    for periodic_coupling in couplings
        Results, NDofs, _ = main(; periodic_coupling, order, mesh_family, Plotter, kwargs...)
        results[periodic_coupling] = (; Results, NDofs)
    end
    return results
end

"""
    boundary_trace_nodes(xgrid, FES, region)

Return the global dofs and y-coordinates of the P1 boundary trace on `region`,
sorted by y. Diagnostic helper for `mortar_edge_functionals`.
"""
function boundary_trace_nodes(xgrid, FES, region)
    xCellNodes = xgrid[CellNodes]
    xCellDofs = FES[CellDofs]
    num_targets(xCellNodes, 1) == num_targets(xCellDofs, 1) ||
        error("boundary_trace_nodes currently only supports H1P1 finite element spaces")
    node2dof = zeros(Int, num_nodes(xgrid))
    for cell in 1:num_cells(xgrid)
        for j in 1:num_targets(xCellNodes, cell)
            node2dof[xCellNodes[j, cell]] = xCellDofs[j, cell]
        end
    end

    coords = xgrid[Coordinates]
    xBFaceNodes = xgrid[BFaceNodes]
    entries = Dict{Int, Float64}()
    for bf in findall(==(region), xgrid[BFaceRegions])
        for j in 1:num_targets(xBFaceNodes, bf)
            node = xBFaceNodes[j, bf]
            entries[node2dof[node]] = coords[2, node]
        end
    end
    dofs = sort!(collect(keys(entries)); by = d -> entries[d])
    ys = [entries[d] for d in dofs]
    return dofs, ys
end

"""
    mortar_edge_functionals(xgrid, FES, A, trace_function;
        source_region = reg_left, target_region = reg_right,
        split_at_source_nodes = true, quadrature_order = 8)

Evaluate the mortar jump moment functionals

```math
    r_a = \\int_{\\Gamma_{\\mathrm{to}}} \\mu_a
          \\bigl(\\mathcal I_h^{\\mathrm{from}} f \\circ T^{-1}
          - (A^\\top f)_{\\mathrm{to}}\\bigr)\\,ds
```

for all P1 trace basis functions ``\\mu_a`` on the target (right) boundary, where
`trace_function(y)` defines the exact trace value on the periodic boundary, `A` is a
periodic coupling matrix in the format returned by `get_periodic_coupling_matrix` /
`get_periodic_mortar_coupling_matrix`, and the source trace is interpolated linearly
from its nodal values. Returns the vector of functionals `(r_a)`.

With `split_at_source_nodes = true`, target intervals are split at all source trace
nodes, making the piecewise-quadratic integrand resolved exactly by the quadrature.
With `split_at_source_nodes = false`, the target cell is integrated with a single
`QuadratureRule{Float64, Edge1D}(quadrature_order)` exactly as in the mortar
assembly; when `quadrature_order` matches `mortar_quadorder` of the mortar coupling
matrix, the resulting functionals vanish up to solver tolerance, while the exact
functionals are nonzero on non-nested traces (showing that the mortar moments are
not quadrature-exact there).
"""
function mortar_edge_functionals(
        xgrid, FES, A, trace_function;
        source_region = reg_left,
        target_region = reg_right,
        split_at_source_nodes = true,
        quadrature_order = 8
    )
    source_dofs, source_ys = boundary_trace_nodes(xgrid, FES, source_region)
    target_dofs, target_ys = boundary_trace_nodes(xgrid, FES, target_region)

    source_vals = trace_function.(source_ys)
    source_vec = zeros(Float64, FES.ndofs)
    source_vec[source_dofs] .= source_vals
    target_vals = (A' * source_vec)[target_dofs]

    function source_trace(y)
        for j in 1:(length(source_ys) - 1)
            if y <= source_ys[j + 1] + 1.0e-12
                t = clamp((y - source_ys[j]) / (source_ys[j + 1] - source_ys[j]), 0.0, 1.0)
                return (1.0 - t) * source_vals[j] + t * source_vals[j + 1]
            end
        end
        return source_vals[end]
    end

    rule = QuadratureRule{Float64, Edge1D}(max(2, quadrature_order))
    residual = zeros(Float64, length(target_dofs))
    for i in 1:(length(target_dofs) - 1)
        ya, yb = target_ys[i], target_ys[i + 1]
        knots = Float64[ya, yb]
        if split_at_source_nodes
            for y in source_ys
                ya < y < yb && push!(knots, y)
            end
        end
        sort!(knots)
        for k in 1:(length(knots) - 1)
            a, b = knots[k], knots[k + 1]
            b > a || continue
            for iq in eachindex(rule.w)
                y = a + (b - a) * rule.xref[iq][1]
                w = (b - a) * rule.w[iq]
                src = source_trace(y)
                t = (y - ya) / (yb - ya)
                tgt = (1.0 - t) * target_vals[i] + t * target_vals[i + 1]
                jump = src - tgt
                residual[i] += w * ((yb - y) / (yb - ya)) * jump
                residual[i + 1] += w * ((y - ya) / (yb - ya)) * jump
            end
        end
    end
    return residual
end

"""
    mortar_edge_functional_diagnostics(; mesh_family = :nonnested,
        n_left = 7, n_right = 5, h_left = 1.0e-1, h_right = 5.0e-2,
        mortar_quadorder = nothing, quadrature_order = 8,
        trace_function = y -> -cos(pi * y) + sin(pi * y))

Evaluate the mortar edge functionals on one mesh for the collocation (`:restriction`),
primal mortar (`:mortar`) and sparse dual mortar (`:dualmortar`) coupling matrices.
For each coupling, returns `exact_functionals`, `exact_norm` and `exact_max`.
For `:mortar` additionally returns the functionals evaluated with the unsplit cell
quadrature rule used in the mortar assembly (`cell_quadrature_functionals`,
`cell_quadrature_norm`) and the quadrature defect
`quadrature_defect_norm = ||exact_functionals - cell_quadrature_functionals||`.
"""
function mortar_edge_functional_diagnostics(;
        mesh_family = :nonnested,
        n_left = 7,
        n_right = 5,
        h_left = 1.0e-1,
        h_right = 5.0e-2,
        mortar_quadorder = nothing,
        quadrature_order = 8,
        trace_function = y -> -cos(π * y) + sin(π * y)
    )
    xgrid = mesh_family == :nonnested ?
        create_non_nested_grid(; n_left, n_right) :
        create_grid(; h_left, h_right)
    FES = FESpace{H1P1{1}}(xgrid)

    function target2source!(y, x)
        y .= x
        y[1] = x[1] - 1
        return nothing
    end

    matrices = Dict{Symbol, Any}(
        :restriction => get_periodic_coupling_matrix(FES, reg_left, reg_right, target2source!; sparsity_tol = 1.0e-10),
        :mortar => get_periodic_mortar_coupling_matrix(FES, reg_left, reg_right, target2source!; mortar_quadorder = mortar_quadorder),
        :dualmortar => get_periodic_dualmortar_coupling_matrix(FES, reg_left, reg_right, target2source!)
    )

    results = Dict{Symbol, Any}()
    for (coupling, A) in matrices
        exact = mortar_edge_functionals(
            xgrid, FES, A, trace_function;
            split_at_source_nodes = true, quadrature_order
        )
        if coupling == :mortar
            cell_rule_order = mortar_quadorder === nothing ? 2 : mortar_quadorder
            cell_quadrature = mortar_edge_functionals(
                xgrid, FES, A, trace_function;
                split_at_source_nodes = false, quadrature_order = cell_rule_order
            )
            results[coupling] = (
                exact_functionals = exact,
                exact_norm = norm(exact),
                exact_max = maximum(abs, exact),
                cell_quadrature_functionals = cell_quadrature,
                cell_quadrature_norm = norm(cell_quadrature),
                quadrature_defect_norm = norm(exact .- cell_quadrature),
            )
        else
            results[coupling] = (
                exact_functionals = exact,
                exact_norm = norm(exact),
                exact_max = maximum(abs, exact),
            )
        end
    end
    return results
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

    ## dual mortar coupling: linear solution still recovered exactly, optimal rates for testcase 2
    ResultsD1, _, _ = main(testcase = 1, nlevels = 2, periodic_coupling = :dualmortar)                     #hide
    @test ResultsD1[end, 1] < 1.0e-12                                                                      #hide
    @test ResultsD1[end, 2] < 1.0e-10                                                                      #hide
    ResultsD2, _, _ = main(testcase = 2, nlevels = 3, h_left = 1.5e-1, h_right = 0.75e-1, periodic_coupling = :dualmortar) #hide
    @test all(isfinite, ResultsD2)                                                                         #hide
    @test log2(ResultsD2[end - 1, 2] / ResultsD2[end, 2]) > 0.9                                            #hide
    @test log2(ResultsD2[end - 1, 1] / ResultsD2[end, 1]) > 1.5                                            #hide

    ## genuine non-nested mesh family: compare all three couplings via helper
    comparison = compare_couplings(testcase = 2, nlevels = 1, n_left = 7, n_right = 5)                    #hide
    @test Set(keys(comparison)) == Set([:restriction, :mortar, :dualmortar])                               #hide
    for coupling in keys(comparison)                                                                       #hide
        @test all(isfinite, comparison[coupling].Results)                                                  #hide
    end                                                                                                    #hide

    ## mortar edge functionals as interface consistency error metric and quadrature check
    diag = mortar_edge_functional_diagnostics(n_left = 7, n_right = 5)                                     #hide
    @test diag[:restriction].exact_norm > diag[:mortar].exact_norm                                         #hide
    @test diag[:restriction].exact_norm > diag[:dualmortar].exact_norm                                     #hide
    @test diag[:mortar].exact_norm > 1.0e-8                                                                #hide
    @test diag[:mortar].cell_quadrature_norm < 1.0e-12                                                     #hide
    @test diag[:mortar].quadrature_defect_norm > 1.0e-8                                                    #hide
    diag_fine = mortar_edge_functional_diagnostics(n_left = 7, n_right = 5, mortar_quadorder = 8)          #hide
    @test diag_fine[:mortar].exact_norm < diag[:mortar].exact_norm                                         #hide

    return nothing                                                                                           #hide
end                                                                                                          #hide

end # module
