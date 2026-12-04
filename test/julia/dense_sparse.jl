# dense_sparse.jl -- DM.full() / DM.sparse(): Julia's Matrix and SparseMatrixCSC, as Python's numpy / scipy.

@testset "DM.full() is a dense Matrix{Float64}" begin
    D = DM(C.diag(Sparsity, 2), [1, 2])
    @test D.full() == [1.0 0.0; 0.0 2.0] && D.full() isa Matrix{Float64}
    @test C.full(DM([1 2 3])) == [1.0 2.0 3.0]
    @test size(DM(2, 0).full()) == (2, 0)
    @test DM(3).full() == fill(3.0, 1, 1)
end

@testset "DM.sparse() needs SparseArrays loaded" begin
    D = DM(C.diag(Sparsity, 2), [1, 2])
    if Base.get(Base.loaded_modules, Base.PkgId(Base.UUID("2f01184e-e22b-5df5-ae63-d93ebab69eaf"), "SparseArrays"), nothing) === nothing
        err = try D.sparse() catch e; e end
        @test err isa C.SwigError && occursin("using SparseArrays", err.msg)
    end
end

using SparseArrays

@testset "DM.sparse() is a SparseMatrixCSC with the DM's pattern" begin
    D = DM(C.diag(Sparsity, 2), [1, 2])
    S = D.sparse()
    @test S isa SparseMatrixCSC{Float64,Int} && nnz(S) == 2 && Matrix(S) == D.full()
    S = C.sparse(DM(C.triplet(Sparsity, 3, 2, [2, 0], [0, 1]), [5, 6]))
    @test size(S) == (3, 2) && findnz(S) == ([3, 1], [1, 2], [5.0, 6.0])
    @test nnz(DM(Sparsity(2, 3)).sparse()) == 0
end
