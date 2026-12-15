# Mortar-based periodic coupling.
#
# Instead of point (Lagrange-type) collocation as in `get_periodic_coupling_matrix`,
# the coupling is defined through a mortar condition: for all testfunctions mu of a
# piecewise polynomial mortar space defined on the boundary region b_to (the "mortar side"),
#
#     ∫ mu ⋅ (u_from ∘ T - u_to) ds = 0,
#
# where T = target2source! maps points x ∈ b_to to the opposite boundary b_from.
# Since the mortar space equals the trace space of FES on b_to, this determines the
# dofs on b_to in terms of the dofs on b_from, encoded in the coupling matrix
#
#     dofᵢ = Σⱼ Aⱼᵢ ⋅ dofⱼ,
#
# where i runs over the dofs on b_to (which are eliminated) and j over the dofs on
# b_from (which are kept), in accordance with `CoupledDofsRestriction`.
#
# The implementation is FE-order agnostic (driven by get_basis/CellDofs of the FEType)
# and currently exposed for H1P1 and H1P2. H1Pk is meant to be added by extending the
# FEType checks and the mortar space construction below (and ensuring quadrature rules
# of sufficiently high order).

"""
    MortarPqInterpolator(FES; quadorder = 2)
An interpolation operator for a continuous Lagrange-type finite element space (H1P1 or
H1P2) on a surface (sub-)grid, which replaces nodal interpolation by a global L2
projection, i.e. the interpolant ``u_h ∈ V_h`` of a function ``f`` is defined by the
moment conditions

```math
    ∫ μ_a ⋅ u_h \\, ds = ∫ μ_a ⋅ f \\, ds \\quad \\text{for all basis functions } μ_a \\text{ of } V_h.
```

The moments are computed with a quadrature rule of the given order on each cell of the
FE space's dofgrid, the (sparse) mass matrix is factorized once at construction time.
This implements the mortar coupling constraint when applied to functions living on the
opposite side of a periodic interface (see `get_periodic_mortar_coupling_matrix`).
"""
struct MortarPqInterpolator{EFT} <: ExtendableFEMBase.AbstractInterpolationOperator
    evaluate!::EFT
end

function MortarPqInterpolator(FES::FESpace{Tv, Ti, FEType}; quadorder = 2) where {Tv, Ti, FEType <: Union{H1P1, H1P2}}
    Xm = FES.dofgrid
    xCoordinates = Xm[Coordinates]
    xdim = size(xCoordinates, 1)
    xCellNodes = Xm[CellNodes]
    xCellRegions = Xm[CellRegions]
    ncells = num_cells(Xm)
    ncomponents = get_ncomponents(FEType)
    coffset = FES.coffset
    xCellDofs = FES[CellDofs]

    EG = Xm[CellGeometries][1]
    if !(EG <: ExtendableGrids.AbstractElementGeometry1D || EG <: ExtendableGrids.Triangle2D)
        error("MortarPqInterpolator: cell geometry $EG not supported (expected Edge1D or Triangle2D)")
    end
    if xdim != dim_element(EG) + 1
        @warn "MortarPqInterpolator: grid does not appear to be a surface grid embedded in one higher dimension"
    end

    # values of the FE reference basis at the quadrature points
    # local dof layout: component-major blocks of `block` dofs (as in the assembly machinery)
    refbasis! = ExtendableFEMBase.get_basis(ON_CELLS, FEType, EG)
    nrows = get_ndofs(ON_CELLS, FEType, EG)
    block = nrows ÷ ncomponents
    @assert num_targets(xCellDofs, 1) == nrows "MortarPqInterpolator: unexpected CellDofs layout"

    # vertices per cell for the geometric (linear) reference -> physical mapping
    ngeom = size(xCellNodes, 1)

    # reference quadrature rule
    # (weights are normalized such that sum(w) = 1, i.e. they are multiplied with the cell measure)
    nquad = max(2, quadorder)
    rule = QuadratureRule{Tv, EG}(nquad)
    nq = length(rule.w)
    RefW = Vector{Tv}(rule.w)
    RefB = zeros(Tv, block, nq) # FE basis values (component 1, shared by all components)
    GeoB = zeros(Tv, ngeom, nq) # linear shape functions for the geometric mapping
    refbasis = zeros(Tv, nrows, ncomponents)
    for iq in 1:nq
        xref = rule.xref[iq]
        fill!(refbasis, 0)
        refbasis!(refbasis, xref)
        RefB[:, iq] .= view(refbasis, 1:block, 1)
        if ncomponents > 1
            for k in 2:ncomponents
                @assert view(refbasis, ((k - 1) * block + 1):(k * block), k) ≈ view(refbasis, 1:block, 1) "MortarPqInterpolator: expects component-independent basis functions"
            end
        end
        if EG <: ExtendableGrids.AbstractElementGeometry1D
            GeoB[1, iq] = 1 - xref[1]
            GeoB[2, iq] = xref[1]
        else
            GeoB[1, iq] = 1 - xref[1] - xref[2]
            GeoB[2, iq] = xref[1]
            GeoB[3, iq] = xref[2]
        end
    end

    # physical quadrature points and weights for all cells
    XQ = zeros(Tv, xdim, ncells * nq)
    WQ = zeros(Tv, ncells * nq)
    for cell in 1:ncells
        nodes = @view xCellNodes[:, cell]
        V = @view xCoordinates[:, nodes]
        # physical cell measure (works for grids embedded in higher dimension)
        if EG <: ExtendableGrids.AbstractElementGeometry1D
            scale = norm(V[:, 2] - V[:, 1])
        else
            scale = 0.5 * norm(LinearAlgebra.cross(V[:, 2] - V[:, 1], V[:, 3] - V[:, 1]))
        end
        for iq in 1:nq
            col = (cell - 1) * nq + iq
            WQ[col] = RefW[iq] * scale
            for j in 1:xdim
                s = Tv(0)
                for n in 1:ngeom
                    s += V[j, n] * GeoB[n, iq]
                end
                XQ[j, col] = s
            end
        end
    end

    # mortar (mass) matrix M[a, b] = ∫ μ_a μ_b ds (component independent, scalar system)
    # local dofs are addressed via CellDofs rows of the first component block
    I = Int[]
    J = Int[]
    Vals = Float64[]
    localdofs = zeros(Int, block)
    for cell in 1:ncells
        dofs_c = @view xCellDofs[:, cell]
        for a in 1:block
            localdofs[a] = dofs_c[a]
            @assert localdofs[a] <= coffset "MortarPqInterpolator: unexpected dof numbering"
        end
        for a in 1:block, b in 1:block
            s = 0.0
            for iq in 1:nq
                col = (cell - 1) * nq + iq
                s += WQ[col] * RefB[a, iq] * RefB[b, iq]
            end
            if s != 0
                push!(I, localdofs[a])
                push!(J, localdofs[b])
                push!(Vals, s)
            end
        end
    end
    M = sparse(I, J, Vals, coffset, coffset)
    F = LinearAlgebra.lu(M)

    QP = QPInfos(Xm; time = 0.0)
    m = zeros(Tv, FES.ndofs)
    sol = zeros(Tv, coffset)

    function evaluate!(target, exact_function!, items; time = 0, params = nothing, kwargs...)
        if items === nothing || isempty(items)
            items = 1:ncells
        end
        fill!(m, 0)
        QP.time = time
        params !== nothing && (QP.params = params)
        result = zeros(eltype(target), ncomponents)
        for cell in items
            QP.item = cell
            QP.cell = cell
            QP.region = xCellRegions[cell]
            dofs_c = @view xCellDofs[:, cell]
            for iq in 1:nq
                col = (cell - 1) * nq + iq
                w = WQ[col]
                if w != 0
                    QP.x .= @view XQ[:, col]
                    exact_function!(result, QP)
                    for a in 1:block
                        v = w * RefB[a, iq]
                        if v != 0
                            ddof = dofs_c[a]
                            for k in 1:ncomponents
                                m[ddof + (k - 1) * coffset] += v * result[k]
                            end
                        end
                    end
                end
            end
        end
        # solve the global moment system M u = m component-wise
        for k in 1:ncomponents
            off = (k - 1) * coffset
            LinearAlgebra.ldiv!(sol, F, view(m, (off + 1):(off + coffset)))
            copyto!(view(target, (off + 1):(off + coffset)), sol)
        end
        return nothing
    end

    return MortarPqInterpolator(evaluate!)
end

"""
    get_periodic_mortar_coupling_matrix(
        FES::FESpace,
        b_from,
        b_to,
        target2source!::Function;
        post_mutation! = ExtendableFEMBase.standard_kernel,
        mask = :auto,
        sparsity_tol = 1.0e-12,
        interpolation_rtol = 1.0e-12,
        mortar_quadorder = nothing
    )

Compute a periodic coupling matrix between two non-matching boundary regions based on a
mortar condition instead of point interpolation (cf. `get_periodic_coupling_matrix`).

The mortar space is the piecewise polynomial trace space of `FES` on the region(s)
`b_to` (the "mortar side"). The coupling is defined by requiring that the moments of
the jump of the (transformed) FE solution across the interface vanish against all mortar
basis functions:

```math
    ∫_Γ μ \\cdot (u_{\\text{from}} \\circ T - u_{\\text{to}}) \\, ds = 0
    \\quad \\text{for all mortar basis functions } μ,
```

where `target2source!(y, x)` maps a point ``x ∈ b\\_to`` to the opposite point
``y ∈ b\\_from``. Since the mortar space equals the trace space on `b_to`, this condition
determines the dofs on `b_to` in terms of the dofs on `b_from`. The return value is a
(𝑛 × 𝑛) sparse matrix 𝐴 encoding `dofᵢ = ∑ⱼ Aⱼᵢ ⋅ dofⱼ`, where i runs over the dofs on
`b_to` (to be eliminated) and j over the dofs on `b_from` (to be kept). It can be used
with `CoupledDofsRestriction` and `CombineDofs` as a drop-in replacement for
`get_periodic_coupling_matrix`, with the (for periodic problems usually irrelevant)
difference that the roles of the coupled boundaries are exchanged.

Notes:
- Currently `H1P1` and `H1P2` FE spaces are supported.
- `mortar_quadorder` refers to the order of the quadrature rules provided by
  `ExtendableFEMBase.QuadratureRule` and defaults to twice the polynomial order of
  `FES`, which gives exact mass and moment matrices for smooth integrands.
- The moment quadrature is exact if the trace mesh of the opposite side, pulled back via
  `target2source!`, is nested into the mortar mesh (e.g. for matching grids). For
  genuinely non-matching grids the integrand has kinks inside the mortar cells, and the
  condition is fulfilled only up to quadrature errors which can be reduced via a higher
  `mortar_quadorder`.
"""
function get_periodic_mortar_coupling_matrix(
        FES::FESpace,
        b_from,
        b_to,
        target2source!::Function;
        post_mutation! = ExtendableFEMBase.standard_kernel,
        mask = :auto,
        sparsity_tol = 1.0e-12,
        interpolation_rtol = 1.0e-12,
        mortar_quadorder = nothing
    )
    FEType = get_FEType(FES)
    @assert FEType <: H1P1 || FEType <: H1P2 "get_periodic_mortar_coupling_matrix currently only supports H1P1 and H1P2 finite elements"

    xgrid = FES.dofgrid
    coords = xgrid[Coordinates]
    xdim = size(coords, 1)
    ncomponents = get_ncomponents(FEType)
    coffset = FES.coffset
    ndofs = FES.ndofs

    b_from = b_from isa Int ? [b_from] : collect(b_from)
    b_to = b_to isa Int ? [b_to] : collect(b_to)

    if mask == :auto
        mask = ones(ncomponents)
    else
        @assert length(mask) == ncomponents "component mask has to match number of components"
    end

    # mortar space: continuous trace space of the same FE order on the b_to boundary subgrid
    FEType_m = FEType <: H1P1 ? H1P1{ncomponents} : H1P2{ncomponents, xdim - 1}
    FESm = FESpace{FEType_m, ON_BFACES}(xgrid; regions = b_to)
    EG_m = FESm.dofgrid[CellGeometries][1]
    if mortar_quadorder === nothing
        mortar_quadorder = 2 * get_polynomialorder(FEType_m, EG_m)
    end
    interpolator = MortarPqInterpolator(FESm; quadorder = mortar_quadorder)
    FESm.interpolators[AT_NODES] = interpolator # replaces the nodal interpolator of H1P1/H1P2

    Xm = FESm.dofgrid
    xCellDofs_m = FESm[CellDofs]
    nrows_m = num_targets(xCellDofs_m, 1)

    # map each mortar (subgrid) dof to the corresponding global dof by matching dof coordinates
    # which are computed for both spaces from the cell assembly convention (local CellDofs order:
    # nodes first, then H1P2 edge dofs in the face/edge item order of the dofmap generation)
    # via a quantized coordinate lookup. This avoids relying on the row order of BFaceDofs,
    # which follows the (canonical) orientation of the FaceDofs generation and not the
    # orientation of the boundary face items.
    xBFaceDofs = FES[BFaceDofs]
    xCellDofs = FES[CellDofs]
    xCellNodes = xgrid[CellNodes]
    xCellGeometries = xgrid[CellGeometries]
    XmCoords = Xm[Coordinates]
    XmCellNodes = Xm[CellNodes]
    xBFaceRegions = xgrid[BFaceRegions]
    is_p2 = FEType <: H1P2

    # bin size for the quantized coordinate lookup
    δ = 1.0e-6 * max(maximum(coords) - minimum(coords), 1.0)
    poskey(p) = ntuple(j -> floor(Int, p[j] / δ), xdim)

    function add_dof_position(dof_at::Dict{Any, Int}, dof, p)
        key = poskey(p)
        if haskey(dof_at, key)
            dof_at[key] != dof && error("get_periodic_mortar_coupling_matrix: dofs $(dof_at[key]) and $dof share the same coordinates at $p")
        else
            dof_at[key] = dof
        end
        return nothing
    end

    function find_dof(dof_at::Dict{Any, Int}, p)
        base = poskey(p)
        dof = get(dof_at, base, 0)
        dof != 0 && return dof
        found = 0
        for offs in Iterators.product(ntuple(_ -> (-1, 0, 1), xdim)...) # probes for bin boundaries
            dof = get(dof_at, ntuple(j -> base[j] + offs[j], xdim), 0)
            if dof != 0
                found == 0 && (found = dof)
                found != dof && error("get_periodic_mortar_coupling_matrix: ambiguous coordinate match at $p")
            end
        end
        return found
    end

    # physical coordinates of the local dofs of a cell (in CellDofs order, first component block)
    # (node dofs at the cell nodes; H1P2 edge dofs at the midpoints of the corresponding
    # face/edge items of the grid, in the item order used by the dofmap generation)
    function local_dof_positions!(pos, cell, cellnodes, xcoords, EG, grid)
        ngeom = length(cellnodes)
        for a in 1:ngeom
            for j in 1:xdim
                pos[j, a] = xcoords[j, cellnodes[a]]
            end
        end
        if is_p2
            if EG <: ExtendableGrids.AbstractElementGeometry1D # midpoint bubble
                for j in 1:xdim
                    pos[j, ngeom + 1] = 0.5 * (xcoords[j, cellnodes[1]] + xcoords[j, cellnodes[2]])
                end
                return ngeom + 1
            elseif EG <: ExtendableGrids.AbstractElementGeometry2D # face midpoints
                nadd = num_faces(EG)
                xCellFaces = grid[CellFaces]
                xFaceNodes = grid[FaceNodes]
                for jj in 1:nadd
                    item = xCellFaces[jj, cell]
                    n1 = xFaceNodes[1, item]
                    n2 = xFaceNodes[2, item]
                    for j in 1:xdim
                        pos[j, ngeom + jj] = 0.5 * (xcoords[j, n1] + xcoords[j, n2])
                    end
                end
                return ngeom + nadd
            elseif EG <: ExtendableGrids.AbstractElementGeometry3D # edge midpoints
                nadd = ExtendableGrids.num_edges(EG)
                xCellEdges = grid[ExtendableGrids.CellEdges]
                xEdgeNodes = grid[EdgeNodes]
                for jj in 1:nadd
                    item = xCellEdges[jj, cell]
                    n1 = xEdgeNodes[1, item]
                    n2 = xEdgeNodes[2, item]
                    for j in 1:xdim
                        pos[j, ngeom + jj] = 0.5 * (xcoords[j, n1] + xcoords[j, n2])
                    end
                end
                return ngeom + nadd
            else
                error("get_periodic_mortar_coupling_matrix: cell geometry $EG not supported")
            end
        end
        return ngeom
    end

    # grid side: coordinates of the dofs of the cells adjacent to b_to, indexed per component
    xBFaceFaces = xgrid[BFaceFaces]
    xFaceCells = xgrid[FaceCells]
    to_cells = Int[]
    for bf in findall(in(b_to), xBFaceRegions)
        cell = xFaceCells[1, xBFaceFaces[bf]]
        @assert cell > 0 "get_periodic_mortar_coupling_matrix: bface $bf has no adjacent cell"
        push!(to_cells, cell)
    end
    unique!(to_cells)
    block_g = num_targets(xCellDofs, 1) ÷ ncomponents
    dof_at = [Dict{Any, Int}() for k in 1:ncomponents]
    pos = zeros(xdim, block_g)
    cellnodes = Vector{Int}(undef, num_targets(xCellNodes, 1))
    for cell in to_cells
        for n in 1:num_targets(xCellNodes, cell)
            cellnodes[n] = xCellNodes[n, cell]
        end
        nloc = local_dof_positions!(pos, cell, view(cellnodes, 1:num_targets(xCellNodes, cell)), coords, xCellGeometries[cell], xgrid)
        @assert nloc == block_g "get_periodic_mortar_coupling_matrix: unexpected CellDofs layout"
        for k in 1:ncomponents, a in 1:nloc
            add_dof_position(dof_at[k], xCellDofs[a + (k - 1) * block_g, cell], view(pos, :, a))
        end
    end

    # mortar side: match local dof coordinates against the grid side
    block_m = nrows_m ÷ ncomponents
    posm = zeros(xdim, block_m)
    mcellnodes = Vector{Int}(undef, num_targets(XmCellNodes, 1))
    map4target = zeros(Int, FESm.ndofs)
    for cell in 1:num_cells(Xm)
        for n in 1:num_targets(XmCellNodes, cell)
            mcellnodes[n] = XmCellNodes[n, cell]
        end
        nlocm = local_dof_positions!(posm, cell, view(mcellnodes, 1:num_targets(XmCellNodes, cell)), XmCoords, Xm[CellGeometries][cell], Xm)
        @assert nlocm == block_m "get_periodic_mortar_coupling_matrix: unexpected CellDofs layout on the mortar grid"
        for jj in 1:nrows_m
            a = (jj - 1) % block_m + 1
            k = (jj - 1) ÷ block_m + 1
            sdof = xCellDofs_m[jj, cell]
            gdof = find_dof(dof_at[k], view(posm, :, a))
            if map4target[sdof] == 0
                map4target[sdof] = gdof
            elseif map4target[sdof] != gdof
                error("get_periodic_mortar_coupling_matrix: mortar dof $sdof found at inconsistent global dofs")
            end
        end
    end
    @assert all(map4target .> 0) "get_periodic_mortar_coupling_matrix: not all mortar dofs could be mapped to the grid"
    @assert length(unique(map4target)) == FESm.ndofs "get_periodic_mortar_coupling_matrix: mortar dofs are not in bijective correspondence with grid dofs on b_to"

    # collect dofs on b_from (dofs that are kept) from the BFaceDofs of the region
    from_dofs = Int[]
    for bf in findall(in(b_from), xBFaceRegions)
        for jj in 1:num_targets(xBFaceDofs, bf)
            dof = xBFaceDofs[jj, bf]
            k = (dof - 1) ÷ coffset + 1
            if mask[k] != 0
                push!(from_dofs, dof)
            end
        end
    end
    unique!(from_dofs)
    sort!(from_dofs)

    # relative tolerance for the search of the mapped quadrature points in the grid
    coord_to = coords[:, xgrid[BFaceNodes][1, findfirst(in(b_to), xBFaceRegions)]]
    coord_from = zero(coord_to)
    target2source!(coord_from, coord_to)
    dist_planes = norm(coord_to - coord_from)

    # evaluation of the (post_mutated) FE function at points mapped to the b_from side
    fe = FEVector(FES)
    fill!(fe.entries, 0)
    eval_point, _ = interpolate_on_boundaryfaces(fe, xgrid, target2source!, post_mutation!; eps = dist_planes * interpolation_rtol)

    um = FEVector(FESm)

    # precompute bounding boxes in b_from-coordinates of the mapped mortar cells and of the
    # support patches of the b_from dofs, to restrict the quadrature work to the relevant patches
    # (relies on target2source! being affine along the mortar cell edges, as for the exactness
    # requirements of the moment quadrature)
    n_mcells = num_cells(Xm)
    cell_box_lo = zeros(xdim, n_mcells)
    cell_box_hi = zeros(xdim, n_mcells)
    ytmp = zeros(xdim)
    for cell in 1:n_mcells
        fill!(view(cell_box_lo, :, cell), Inf)
        fill!(view(cell_box_hi, :, cell), -Inf)
        for n in 1:num_targets(XmCellNodes, cell)
            target2source!(ytmp, XmCoords[:, XmCellNodes[n, cell]])
            for j in 1:xdim
                cell_box_lo[j, cell] = min(cell_box_lo[j, cell], ytmp[j])
                cell_box_hi[j, cell] = max(cell_box_hi[j, cell], ytmp[j])
            end
        end
    end

    # support boxes of the b_from dofs = bounding boxes of all cells containing the dof
    is_from = falses(ndofs)
    is_from[from_dofs] .= true
    dof_box_lo = zeros(xdim, ndofs)
    dof_box_hi = zeros(xdim, ndofs)
    lo_d = fill(Inf, xdim)
    hi_d = fill(-Inf, xdim)
    for cell in 1:num_cells(xgrid)
        # quick rejection: cells without from-dofs cannot contribute to any support box
        # (note: fetching the column once per cell, scalar Adjacency indexing allocates views)
        dofs_c = @view xCellDofs[:, cell]
        hasfrom = false
        for dof in dofs_c
            if is_from[dof]
                hasfrom = true
                break
            end
        end
        hasfrom || continue
        fill!(lo_d, Inf)
        fill!(hi_d, -Inf)
        for n in 1:num_targets(xCellNodes, cell)
            node = xCellNodes[n, cell]
            for d in 1:xdim
                c = coords[d, node]
                lo_d[d] = min(lo_d[d], c)
                hi_d[d] = max(hi_d[d], c)
            end
        end
        for jj in 1:length(dofs_c)
            dof = dofs_c[jj]
            if is_from[dof]
                for d in 1:xdim
                    dof_box_lo[d, dof] = min(dof_box_lo[d, dof], lo_d[d])
                    dof_box_hi[d, dof] = max(dof_box_hi[d, dof], hi_d[d])
                end
            end
        end
    end

    all_mcells = 1:n_mcells

    A = ExtendableSparseMatrix(ndofs, ndofs)
    items = Int[]
    for dof in from_dofs
        # mortar cells which may overlap the mapped support of the basis function at `dof`
        empty!(items)
        for cell in 1:n_mcells
            overlaps = true
            for d in 1:xdim
                if cell_box_hi[d, cell] < dof_box_lo[d, dof] || cell_box_lo[d, cell] > dof_box_hi[d, dof]
                    overlaps = false
                    break
                end
            end
            if overlaps
                push!(items, cell)
            end
        end

        # apply the mortar interpolator to the unit basis function at `dof`
        fe.entries[dof] = 1
        fill!(um.entries, 0)
        interpolate!(um.entries, FESm, AT_NODES, eval_point; items = isempty(items) ? all_mcells : items)
        fe.entries[dof] = 0

        # the resulting coefficients define the b_to dofs in terms of this b_from dof
        for sdof in 1:FESm.ndofs
            value = um.entries[sdof]
            if abs(value) > sparsity_tol
                A[dof, map4target[sdof]] = value
            end
        end
    end

    sp_result = sparse(A)

    if nnz(sp_result) == 0
        @warn "no coupling found. Are the grid boundary regions and the target2source! method correct?"
    end

    return sp_result
end
