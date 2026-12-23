# Dual-mortar-based periodic coupling for 2D problems (1D interface traces), H1P1.
#
# Unlike `get_periodic_mortar_coupling_matrix` (primal mortar: the moment conditions are
# tested against the continuous trace basis on `b_to`, which requires solving with the
# interface mass matrix), here the mortar (test) basis is the biorthogonal dual of the
# continuous P1 trace space on `b_to`. For a slave node j it consists of the
# piecewise linear functions
#
#     psi_j|_E = (2*lambda_j - lambda_n) / h_E
#
# on each edge E = (j, n) adjacent to j (and zero elsewhere), which satisfy the
# biorthogonality relation
#
#     int_E psi_j phi_k ds = delta_jk
#
# for the continuous trace basis functions phi_k, edge-locally and exactly (the psi_j are
# discontinuous at the outer nodes of their support, which is irrelevant for test
# functions). The mortar condition
#
#     int psi_j (u_from o T - u_to) ds = 0   for all slave nodes j
#
# then directly expresses each dof on `b_to` as a local (patch-sized) linear combination
# of dofs on `b_from`, without any mass matrix inversion:
#
#     A[i, j] = int_E psi_j (phi_i o T) ds,
#
# where i runs over the dofs on `b_from` (columns are kept) and j over the dofs on `b_to`
# (rows are eliminated), in the same storage format as `get_periodic_coupling_matrix` /
# `get_periodic_mortar_coupling_matrix` for use with `CoupledDofsRestriction`/`CombineDofs`.

"""
    get_periodic_dualmortar_coupling_matrix(
        FES::FESpace,
        b_from,
        b_to,
        target2source!::Function;
        post_mutation! = ExtendableFEMBase.standard_kernel,
        mask = :auto,
        sparsity_tol = 1.0e-12,
        interpolation_rtol = 1.0e-12
    )

Compute a periodic coupling matrix between two non-matching boundary regions based on a
dual mortar condition: the moments of the jump across the interface are tested against
the compactly supported L2-dual basis of the P1 trace space on `b_to` (see the
file-level description), so that each coupling coefficient is a patch-local integral and
the result is a sparse matrix with row sparsity comparable to the collocation coupling
(`get_periodic_coupling_matrix`). No global linear system is solved.

Uses the same conventions for the arguments and the returned matrix as
`get_periodic_mortar_coupling_matrix`.

Notes:
- Currently restricted to H1P1 FE spaces on 2D grids (the interface trace is a 1D mesh,
  on which the dual basis (2*lambda_j - lambda_n)/h_E is exact). On 2D interface meshes
  (3D grids) face-local biorthogonal P1 duals do not exist in general, use the primal
  variant `get_periodic_mortar_coupling_matrix` there.
- The quadrature on each `b_to` edge is split at the mapped trace nodes of `b_from`, so
  that the moments of piecewise linear integrands are computed exactly. This relies on
  `target2source!` being affine along the interface edges (as for translational or
  rotationally periodic straight interfaces) and on both interface traces being
  piecewise straight between their trace nodes.
"""
function get_periodic_dualmortar_coupling_matrix(
        FES::FESpace,
        b_from,
        b_to,
        target2source!::Function;
        post_mutation! = ExtendableFEMBase.standard_kernel,
        mask = :auto,
        sparsity_tol = 1.0e-12,
        interpolation_rtol = 1.0e-12,
    )
    FEType = get_FEType(FES)
    @assert FEType <: H1P1 "get_periodic_dualmortar_coupling_matrix currently only supports H1P1 finite elements"

    xgrid = FES.dofgrid
    coords = xgrid[Coordinates]
    xdim = size(coords, 1)
    @assert xdim == 2 "get_periodic_dualmortar_coupling_matrix currently only supports 2D grids (1D interface traces)"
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

    xBFaceNodes = xgrid[BFaceNodes]
    xBFaceRegions = xgrid[BFaceRegions]
    to_bfaces = findall(in(b_to), xBFaceRegions)
    from_bfaces = findall(in(b_from), xBFaceRegions)

    # node -> (first-component) dof map via a cell scan
    # (for H1P1 the CellDofs rows 1:num_targets(CellNodes) are the node dofs)
    δ = 1.0e-6 * max(maximum(coords) - minimum(coords), 1.0)
    poskey(p) = ntuple(j -> floor(Int, p[j] / δ), xdim)
    dof_at = Dict{Any, Int}()
    xCellNodes = xgrid[CellNodes]
    xCellDofs = FES[CellDofs]
    for cell in 1:num_cells(xgrid)
        for a in 1:num_targets(xCellNodes, cell)
            key = poskey(coords[:, xCellNodes[a, cell]])
            dof = xCellDofs[a, cell]
            if haskey(dof_at, key)
                dof_at[key] != dof && error("get_periodic_dualmortar_coupling_matrix: dofs $(dof_at[key]) and $dof share the same coordinates")
            else
                dof_at[key] = dof
            end
        end
    end
    function find_dof(p)
        base = poskey(p)
        dof = get(dof_at, base, 0)
        dof != 0 && return dof
        found = 0
        for offs in Iterators.product(ntuple(_ -> (-1, 0, 1), xdim)...) # probes for bin boundaries
            dof = get(dof_at, ntuple(j -> base[j] + offs[j], xdim), 0)
            if dof != 0
                found == 0 && (found = dof)
                found != dof && error("get_periodic_dualmortar_coupling_matrix: ambiguous coordinate match at $p")
            end
        end
        return found
    end

    # slave (b_to) edges with precomputed quadrature subdivision
    # breakpoints at the pullbacks of the master (b_from) trace nodes, which are the
    # kink positions of the master trace basis composed with target2source!
    master_nodes = Vector{Float64}[]
    for bf in from_bfaces
        for n in 1:num_targets(xBFaceNodes, bf)
            p = coords[:, xBFaceNodes[n, bf]]
            any(q -> norm(q - p) < 10 * δ, master_nodes) || push!(master_nodes, p)
        end
    end

    # slave trace nodes at the ends of the trace chain have a single adjacent slave edge,
    # their dual function requires the doubled normalization 2*(2*lambda_j - lambda_n)/h_E
    # to preserve the biorthogonality int psi_j phi_k ds = delta_jk
    to_node_count = Dict{Int, Int}()
    for bf in to_bfaces
        for n in 1:num_targets(xBFaceNodes, bf)
            to_node_count[xBFaceNodes[n, bf]] = get(to_node_count, xBFaceNodes[n, bf], 0) + 1
        end
    end

    DualEdge = (p1 = Vector{Float64}(), dp = Vector{Float64}(), dof1 = 0, dof2 = 0, m1 = 1.0, m2 = 1.0, intervals = Tuple{Float64, Float64}[])
    edges = typeof(DualEdge)[]
    for bf in to_bfaces
        n1 = xBFaceNodes[1, bf]
        n2 = xBFaceNodes[2, bf]
        p1 = coords[:, n1]
        p2 = coords[:, n2]
        dof1 = find_dof(p1)
        dof2 = find_dof(p2)
        (dof1 > 0 && dof2 > 0) || error("get_periodic_dualmortar_coupling_matrix: boundary node of region $b_to not found in the grid")

        # affine image of the edge on the master side, used to pull back the master nodes
        q1 = zeros(xdim)
        q2 = zeros(xdim)
        target2source!(q1, p1)
        target2source!(q2, p2)
        v = q2 - q1
        vv = sum(v .* v)
        vv > 0 || error("get_periodic_dualmortar_coupling_matrix: degenerate image of boundary face $bf")

        ts = [0.0, 1.0]
        for y in master_nodes
            t = sum((y - q1) .* v) / vv
            if -1.0e-9 < t < 1 + 1.0e-9
                norm(q1 + clamp(t, 0, 1) * v - y) < max(1.0e-8, 1.0e-6 * norm(v)) && push!(ts, clamp(t, 0, 1))
            end
        end
        sort!(ts)
        merged = [ts[1]]
        for t in @view ts[2:end]
            t - merged[end] > 1.0e-8 && push!(merged, t)
        end
        ts = merged
        intervals = Tuple{Float64, Float64}[]
        for i in 1:(length(ts) - 1)
            ts[i + 1] - ts[i] > 1.0e-10 && push!(intervals, (ts[i], ts[i + 1]))
        end
        push!(edges, (p1 = copy(p1), dp = copy(p2 - p1), dof1 = dof1, dof2 = dof2, m1 = to_node_count[n1] == 1 ? 2.0 : 1.0, m2 = to_node_count[n2] == 1 ? 2.0 : 1.0, intervals = intervals))
    end

    # keep (row) dofs on b_from
    from_dofs = Int[]
    for bf in from_bfaces
        for n in 1:num_targets(xBFaceNodes, bf)
            dof = find_dof(coords[:, xBFaceNodes[n, bf]])
            dof > 0 || error("get_periodic_dualmortar_coupling_matrix: boundary node of region $b_from not found in the grid")
            for k in 1:ncomponents
                mask[k] != 0 && push!(from_dofs, dof + (k - 1) * coffset)
            end
        end
    end
    unique!(from_dofs)
    sort!(from_dofs)

    # evaluation of the (post_mutated) FE function at points mapped to the b_from side
    coord_to = coords[:, xBFaceNodes[1, to_bfaces[1]]]
    coord_from = zero(coord_to)
    target2source!(coord_from, coord_to)
    dist_planes = norm(coord_to - coord_from)

    fe = FEVector(FES)
    fill!(fe.entries, 0)
    eval_point, _ = interpolate_on_boundaryfaces(fe, xgrid, target2source!, post_mutation!; eps = dist_planes * interpolation_rtol)

    QP = QPInfos(xgrid; time = 0.0)
    xtmp = zeros(xdim)
    res = zeros(ncomponents)

    # two-point Gauss rule (exact for the piecewise quadratic integrands psi_j * phi_i o T)
    g = 1 / sqrt(Float64(3))
    gs = (-g, g)

    A = ExtendableSparseMatrix(ndofs, ndofs)
    col = zeros(Float64, ndofs)
    for dof in from_dofs
        fill!(col, 0)
        fe.entries[dof] = 1
        for E in edges
            for (ta, tb) in E.intervals
                tm = 0.5 * (ta + tb)
                dh = 0.5 * (tb - ta)
                for s in gs
                    t = tm + dh * s
                    for j in 1:xdim
                        xtmp[j] = E.p1[j] + t * E.dp[j]
                    end
                    QP.x .= xtmp
                    eval_point(res, QP)
                    # psi_1 * ds = m1 * (2 - 3t) dt, psi_2 * ds = m2 * (3t - 1) dt (the h_E factors cancel)
                    c1 = dh * E.m1 * (2 - 3 * t)
                    c2 = dh * E.m2 * (3 * t - 1)
                    for k in 1:ncomponents
                        v = res[k]
                        v != 0 && (col[E.dof1 + (k - 1) * coffset] += c1 * v; col[E.dof2 + (k - 1) * coffset] += c2 * v)
                    end
                end
            end
        end
        fe.entries[dof] = 0
        for j in 1:ndofs
            abs(col[j]) > sparsity_tol && (A[dof, j] = col[j])
        end
    end

    sp_result = sparse(A)

    if nnz(sp_result) == 0
        @warn "no coupling found. Are the grid boundary regions and the target2source! method correct?"
    end

    return sp_result
end
