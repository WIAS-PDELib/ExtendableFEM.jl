function run_test_helper_functions()

    # check if coords are opposite to each other
    function test_coords(X, Y, xgrid, is_opposite)
        coords = xgrid[Coordinates]
        for (x, y) in zip(X, Y)
            if @views !is_opposite(coords[:, x], coords[:, y])
                @show coords[:, x] coords[:, y]
                return false
            end
        end
        return true
    end


    @testset "get_periodic_coupling_info" begin

        xgrid = simplexgrid(0:100, 0:100)
        # couple left <-> right
        let
            is_opposite(x, y) = abs(x[2] - y[2]) < 1.0e-12
            FES = FESpace{H1Pk{1, 2, 1}}(xgrid)
            X, Y, F = get_periodic_coupling_info(FES, xgrid, 4, 2, is_opposite)
            @test test_coords(X, Y, xgrid, is_opposite)
        end
        # couple top <-> bottom
        let
            is_opposite(x, y) = abs(x[1] - y[1]) < 1.0e-12
            FES = FESpace{H1Pk{1, 2, 1}}(xgrid)
            X, Y, F = get_periodic_coupling_info(FES, xgrid, 1, 3, is_opposite)
            @test test_coords(X, Y, xgrid, is_opposite)
        end
    end


    # check if matrix is a proper coupling matrix
    # for testing, we assume that the FES on the "from" boundary is
    # contained in the FES in the "to" boundary
    function test_matrix(matrix; structured_grid = true)

        if structured_grid
            # only 1.0 entries!
            if findfirst(≉(1.0, atol = 1.0e-8), matrix.nzval) !== nothing
                @show "found entries ≉ 1.0 "
                return false
            end

            # at most one entry in each col
            for i in 1:size(matrix, 2)
                if sum(matrix[:, i]) > 1.0 + 1.0e-8
                    @show sum(matrix[:, i]) i
                    return false
                end
            end
        end

        # col sum is 0.0 or 1.0
        for i in 1:size(matrix, 1)
            col_cum = sum(matrix[:, i])
            if !(col_cum == 0.0 || col_cum ≈ 1.0)
                @show col_cum i
                return false
            end
        end

        return true
    end

    @testset "get_periodic_coupling_matrix" begin

        # combine left/right at x=0/1
        function target2source!(y, x)
            y .= x
            y[1] = 1 - x[1]
            return nothing
        end

        let # 3D P1
            xgrid = simplexgrid(0:0.1:1.0, 0:0.1:1.0, 0:0.1:1.0)
            FES = FESpace{H1P1{1}}(xgrid)
            A = get_periodic_coupling_matrix(FES, 4, 2, target2source!, sparsity_tol = 1.0e-8)
            @test test_matrix(A)
        end

        let # 3D P2 with 2 components
            xgrid = simplexgrid(0:0.5:1.0, 0:0.5:1.0, 0:0.5:1.0)
            FES = FESpace{H1P2{2, 3}}(xgrid)
            A = get_periodic_coupling_matrix(FES, 4, 2, target2source!, sparsity_tol = 1.0e-8)
            @test test_matrix(A)
        end

        let # 2D unstructured
            b = SimplexGridBuilder(Generator = Triangulate)
            grid1 = simplexgrid(0:1.0, 0:1.0)
            grid2 = simplexgrid(0:1.0, 0:0.5:1.0)
            bregions!(b, grid1, 1 => 1, 3 => 3, 4 => 4)
            bregions!(b, grid2, 2 => 2)
            xgrid = simplexgrid(b)

            FES = FESpace{H1P1{1}}(xgrid)
            A = get_periodic_coupling_matrix(FES, 4, 2, target2source!, sparsity_tol = 1.0e-8)
            @test test_matrix(A; structured_grid = false)
        end
    end

    # positions of the (scalar) dofs of FES on the boundary region of a 2D grid
    # (nodes + edge midpoints for P2), independent of boundary face orientations
    function mortar_dof_positions(FES, xgrid, region)
        coords = xgrid[Coordinates]
        dofs = FES[BFaceDofs]
        xn = xgrid[CellNodes]
        xC = FES[CellDofs]
        dof2node = zeros(Int, FES.coffset)
        for c in 1:num_cells(xgrid)
            for j in 1:num_targets(xn, c)
                dof2node[xC[j, c]] = xn[j, c]
            end
        end
        positions = Dict{Int, Vector{Float64}}()
        for bf in findall(==(region), xgrid[BFaceRegions])
            nodes = xgrid[BFaceNodes][:, bf]
            mid = sum(coords[:, nodes]; dims = 2)[:] / length(nodes)
            for j in 1:num_targets(dofs, bf)
                d = dofs[j, bf]
                positions[d] = dof2node[d] != 0 ? coords[:, dof2node[d]] : mid
            end
        end
        return positions
    end

    # check that the coupling matrix reproduces polynomial fields up to the
    # FE polynomial order, i.e. u_to = G u_src with G[e, j] = A[j, e] is exact
    function test_mortar_patchtest(FES, xgrid, A, b_from, b_to, target2source!)
        xdim = size(xgrid[Coordinates], 1)
        src_pos = mortar_dof_positions(FES, xgrid, b_from)
        to_pos = mortar_dof_positions(FES, xgrid, b_to)
        src_dofs = sort(collect(keys(src_pos)))
        to_dofs = sort(collect(keys(to_pos)))
        @test length(src_dofs) * get_ncomponents(get_FEType(FES)) <= FES.ndofs
        p = get_polynomialorder(get_FEType(FES), Triangle2D)
        ff_list = Any[x -> 1.0, x -> x[1], x -> x[2]]
        if p >= 2
            append!(ff_list, [x -> x[1]^2, x -> x[2]^2, x -> x[1] * x[2]])
        end
        y = zeros(xdim)
        for ff in ff_list
            u_src = zeros(FES.ndofs)
            for dof in src_dofs
                u_src[dof] = ff(src_pos[dof])
            end
            u_to = A' * u_src
            expected = map(to_dofs) do dof
                target2source!(y, to_pos[dof])
                ff(copy(y))
            end
            @test norm(u_to[to_dofs] - expected) < 1.0e-10
        end
        return
    end

    @testset "get_periodic_mortar_coupling_matrix" begin

        # combine left/right at x=0/1
        function target2source!(y, x)
            y .= x
            y[1] = 1 - x[1]
            return nothing
        end

        let # 2D matching: mortar coupling must reproduce the collocation coupling
            xgrid = simplexgrid(0:0.25:1.0, 0:0.25:1.0)
            FES = FESpace{H1P1{1}}(xgrid)
            A = get_periodic_mortar_coupling_matrix(FES, 4, 2, target2source!)
            B = get_periodic_coupling_matrix(FES, 4, 2, target2source!, sparsity_tol = 1.0e-8)
            @test norm(A - B) < 1.0e-12
            test_mortar_patchtest(FES, xgrid, A, 4, 2, target2source!)
        end

        let # 3D matching: mortar coupling must reproduce the collocation coupling
            xgrid = simplexgrid(0:0.5:1.0, 0:0.5:1.0, 0:0.5:1.0)
            FES = FESpace{H1P1{1}}(xgrid)
            A = get_periodic_mortar_coupling_matrix(FES, 4, 2, target2source!)
            B = get_periodic_coupling_matrix(FES, 4, 2, target2source!, sparsity_tol = 1.0e-8)
            @test norm(A - B) < 1.0e-12
        end

        let # 3D matching, vector valued
            xgrid = simplexgrid(0:0.5:1.0, 0:0.5:1.0, 0:0.5:1.0)
            FES = FESpace{H1P1{2}}(xgrid)
            A = get_periodic_mortar_coupling_matrix(FES, 4, 2, target2source!)
            B = get_periodic_coupling_matrix(FES, 4, 2, target2source!, sparsity_tol = 1.0e-8)
            @test norm(A - B) < 1.0e-12
        end

        let # 2D unstructured non-matching: affine functions must be reproduced exactly
            b = SimplexGridBuilder(Generator = Triangulate)
            grid1 = simplexgrid(0:1.0, 0:(1 / 3):1.0)
            grid2 = simplexgrid(0:1.0, 0:0.5:1.0)
            bregions!(b, grid1, 1 => 1, 3 => 3, 4 => 4)
            bregions!(b, grid2, 2 => 2)
            xgrid = simplexgrid(b)

            FES = FESpace{H1P1{1}}(xgrid)
            A = get_periodic_mortar_coupling_matrix(FES, 4, 2, target2source!)
            test_mortar_patchtest(FES, xgrid, A, 4, 2, target2source!)
        end

        let # 2D H1P2 matching: mortar coupling must reproduce the collocation coupling
            xgrid = simplexgrid(0:0.5:1.0, 0:0.5:1.0)
            FES = FESpace{H1P2{1, 2}}(xgrid)
            A = get_periodic_mortar_coupling_matrix(FES, 4, 2, target2source!)
            B = get_periodic_coupling_matrix(FES, 4, 2, target2source!, sparsity_tol = 1.0e-8)
            @test norm(A - B) < 1.0e-12
            test_mortar_patchtest(FES, xgrid, A, 4, 2, target2source!)
        end

        let # 3D H1P2 matching: mortar coupling must reproduce the collocation coupling
            xgrid = simplexgrid(0:0.5:1.0, 0:0.5:1.0, 0:0.5:1.0)
            FES = FESpace{H1P2{1, 3}}(xgrid)
            A = get_periodic_mortar_coupling_matrix(FES, 4, 2, target2source!)
            B = get_periodic_coupling_matrix(FES, 4, 2, target2source!, sparsity_tol = 1.0e-8)
            @test norm(A - B) < 1.0e-12
        end

        let # 3D H1P2 matching, vector valued
            xgrid = simplexgrid(0:0.5:1.0, 0:0.5:1.0, 0:0.5:1.0)
            FES = FESpace{H1P2{2, 3}}(xgrid)
            A = get_periodic_mortar_coupling_matrix(FES, 4, 2, target2source!)
            B = get_periodic_coupling_matrix(FES, 4, 2, target2source!, sparsity_tol = 1.0e-8)
            @test norm(A - B) < 1.0e-12
        end

        let # 2D H1P2 unstructured non-matching: quadratic functions must be reproduced exactly
            b = SimplexGridBuilder(Generator = Triangulate)
            grid1 = simplexgrid(0:1.0, 0:(1 / 3):1.0)
            grid2 = simplexgrid(0:1.0, 0:0.5:1.0)
            bregions!(b, grid1, 1 => 1, 3 => 3, 4 => 4)
            bregions!(b, grid2, 2 => 2)
            xgrid = simplexgrid(b)

            FES = FESpace{H1P2{1, 2}}(xgrid)
            A = get_periodic_mortar_coupling_matrix(FES, 4, 2, target2source!)
            test_mortar_patchtest(FES, xgrid, A, 4, 2, target2source!)
        end
    end

    @testset "get_periodic_dualmortar_coupling_matrix" begin

        # combine left/right at x=0/1
        function target2source!(y, x)
            y .= x
            y[1] = 1 - x[1]
            return nothing
        end

        let # 2D matching: dual mortar coupling must reproduce the collocation coupling
            xgrid = simplexgrid(0:0.25:1.0, 0:0.25:1.0)
            FES = FESpace{H1P1{1}}(xgrid)
            A = get_periodic_dualmortar_coupling_matrix(FES, 4, 2, target2source!)
            B = get_periodic_coupling_matrix(FES, 4, 2, target2source!, sparsity_tol = 1.0e-8)
            @test norm(A - B) < 1.0e-12
            test_mortar_patchtest(FES, xgrid, A, 4, 2, target2source!)
        end

        let # 2D matching, vector valued
            xgrid = simplexgrid(0:0.25:1.0, 0:0.25:1.0)
            FES = FESpace{H1P1{2}}(xgrid)
            A = get_periodic_dualmortar_coupling_matrix(FES, 4, 2, target2source!)
            B = get_periodic_coupling_matrix(FES, 4, 2, target2source!, sparsity_tol = 1.0e-8)
            @test norm(A - B) < 1.0e-12
        end

        let # 2D unstructured non-matching: affine functions must be reproduced exactly
            b = SimplexGridBuilder(Generator = Triangulate)
            grid1 = simplexgrid(0:1.0, 0:(1 / 3):1.0)
            grid2 = simplexgrid(0:1.0, 0:0.5:1.0)
            bregions!(b, grid1, 1 => 1, 3 => 3, 4 => 4)
            bregions!(b, grid2, 2 => 2)
            xgrid = simplexgrid(b)

            FES = FESpace{H1P1{1}}(xgrid)
            A = get_periodic_dualmortar_coupling_matrix(FES, 4, 2, target2source!)
            test_mortar_patchtest(FES, xgrid, A, 4, 2, target2source!)
        end
    end

    return nothing
end
