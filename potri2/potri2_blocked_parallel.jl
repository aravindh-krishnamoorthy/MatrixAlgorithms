################################################################################
# This file is a part of the package: MatrixAlgorithms
# Released under the MIT license, see LICENSE file for details.
# Copyright (C) 2023 Aravindh Krishnamoorthy and contributors.
# Contains reviewed and tested contributions from ChatGPT 5.2 Thinking
################################################################################

################################################################################
# Invert a positive definite matrix using the algorithm in
# "Matrix Inversion Using Cholesky Decomposition", by Aravindh Krishnamoorthy
#   and Deepak Menon, arXiv:1111.4144.
################################################################################
# Blocked parallel version
#
# Notes:
# - This refactor keeps the blocked algorithm from potri2_blocked_parallel.jl.
# - Scheduling is selectable with the schedule keyword.
#   schedule = :coarse_tiled uses a coarse tiled wavefront by default.
#   schedule = :anti_diagonal preserves the original outer-block wavefront.
# - bs_row is used only as an INNER row-panel size inside potri2_bo!, so the
#   off-diagonal block solve can be performed in smaller row chunks.
# - This implementation is for uplo = 'L'.
################################################################################

@inline _bstart(b::Integer, bs::Integer) = (b - 1) * bs + 1
@inline _bstop(b::Integer, bs::Integer, n::Integer) = min(b * bs, n)
@inline _brange(b::Integer, bs::Integer, n::Integer) = _bstart(b, bs):_bstop(b, bs, n)

@inline function potri2_bd!(
    X::StridedMatrix{T},
    bdiag::Integer,
    bs_col::Integer,
    W::StridedMatrix{T},
    bvec::StridedVector{T},
    rhs::StridedVector{T},
) where {T<:Number}
    n  = size(X, 1)
    jr = _brange(bdiag, bs_col, n)
    jb = length(jr)
    j  = last(jr)

    Tinit = view(W, 1:jb, 1:jb)
    if j < n
        mul!(Tinit, view(X, jr, j+1:n), view(X, j+1:n, jr))
    else
        fill!(Tinit, zero(T))
    end

    _potri2_inner!(view(X, jr, jr), Tinit, view(bvec, 1:jb), view(rhs, 1:jb))
    return X
end

@inline function _potri2_inner!(
    R::StridedMatrix{T},
    Tinit::StridedMatrix{T},
    b::StridedVector{T},
    rhs::StridedVector{T},
) where {T<:Number}
    n = size(R, 1)
    @inbounds for i = 1:n
        b[i] = Tinit[i, n]
    end

    @views for j = n:-1:1
        x = view(rhs, 1:j)
        copyto!(x, view(b, 1:j))
        @inbounds for i = 1:j
            x[i] = -x[i]
        end
        @inbounds x[j] += one(T)

        A = view(R, 1:j, 1:j)
        ldiv!(UpperTriangular(A), x)

        @inbounds for i = 1:j
            R[j, i] = conj(x[i])
        end

        if j > 1
            A2 = view(R, 1:j-1, j:n)
            v  = view(R, j:n, j-1)
            y  = view(b, 1:j-1)
            mul!(y, A2, v)
            @inbounds for i = 1:j-1
                y[i] += Tinit[i, j-1]
            end
        end
    end

    @inbounds for i = 1:n
        for j = i+1:n
            R[i, j] = conj(R[j, i])
        end
    end

    return R
end

@inline function potri2_bo!(
    X::StridedMatrix{T},
    brow::Integer,
    bcol::Integer,
    bs_col::Integer,
    bs_row::Integer,
    W::StridedMatrix{T},
) where {T<:Number}
    n = size(X, 1)
    @assert brow > bcol

    # Current diagonal block columns (the RHS block columns)
    jr = _brange(brow, bs_col, n)
    jb = length(jr)
    j  = last(jr)

    # Earlier block rows / columns for this off-diagonal block
    cr = _brange(bcol, bs_col, n)
    cb = length(cr)

    B = view(W, 1:cb, 1:jb)

    if j < n
        mul!(B, view(X, cr, j+1:n), view(X, j+1:n, jr))
    else
        fill!(B, zero(T))
    end

    mul!(B, view(X, cr, jr), view(X, jr, jr), one(T), one(T))

    for bp = bcol+1:brow-1
        pr = _brange(bp, bs_col, n)
        mul!(B, view(X, cr, pr), adjoint(view(X, jr, pr)), one(T), one(T))
    end

    for pend = cb:-bs_row:1
        pstart = max(1, pend - bs_row + 1)
        ploc   = pstart:pend
        pr     = cr[ploc]
        P      = view(B, ploc, :)

        if pend < cb
            qloc = (pend + 1):cb
            qr   = cr[qloc]
            mul!(P, view(X, pr, qr), view(B, qloc, :), one(T), one(T))
        end

        P .*= -one(T)
        ldiv!(UpperTriangular(view(X, pr, pr)), P)
    end

    @views X[jr, cr] .= B'
    return X
end

function potri2_blocked_parallel!(
    uplo::Char,
    X::StridedMatrix{T};
    bs_col::Int = 64,
    bs_row::Int = bs_col,
    schedule::Symbol = :coarse_tiled,
    coarse_tile_blocks::Int = 4,
) where {T<:Number}
    n = size(X, 1)
    @assert size(X, 2) == n
    @assert bs_col > 0
    @assert bs_row > 0
    @assert coarse_tile_blocks > 0

    if uplo == 'U'
        @inbounds for i = 1:n
            di = X[i, i]
            for k = i:n
                X[i, k] = di * X[i, k]
            end
        end
    else
        @inbounds for i = 1:n
            di = X[i, i]
            for k = i:n
                X[i, k] = di * conj(X[k, i])
            end
        end
    end

    nblk = cld(n, bs_col)
    nt   = Threads.maxthreadid()
    Wwrk = [Matrix{T}(undef, bs_col, bs_col) for _ = 1:nt]
    bwrk = [Vector{T}(undef, bs_col) for _ = 1:nt]
    xwrk = [Vector{T}(undef, bs_col) for _ = 1:nt]

    if schedule == :anti_diagonal
        # Anti-diagonal wavefront on OUTER square blocks of size bs_col.
        # Wave index is brow + bcol, traversed from bottom-right to top-left.
        for wave = 2nblk:-1:2
            clo = max(1, wave - nblk)
            chi = min(nblk, fld(wave, 2))

            Threads.@threads for bcol = clo:chi
                brow = wave - bcol
                if brow < bcol
                    continue
                end

                tid = Threads.threadid()
                if brow == bcol
                    potri2_bd!(X, brow, bs_col, Wwrk[tid], bwrk[tid], xwrk[tid])
                else
                    potri2_bo!(X, brow, bcol, bs_col, bs_row, Wwrk[tid])
                end
            end
        end
    elseif schedule == :coarse_tiled
        # Coarse tiled wavefront over macrotiles of OUTER blocks.
        # Each macrotile contains up to coarse_tile_blocks x coarse_tile_blocks
        # bs_col-sized blocks. Macrotiles are scheduled by anti-diagonal wavefront,
        # while work inside each macrotile is executed row-wise from right to left
        # to improve cache reuse for X[jr, jr], X[j+1:n, jr], and X[jr, pr].
        ntile = cld(nblk, coarse_tile_blocks)
        for twave = 2ntile:-1:2
            tlo = max(1, twave - ntile)
            thi = min(ntile, fld(twave, 2))

            Threads.@threads for tcol = tlo:thi
                trow = twave - tcol
                if trow < tcol
                    continue
                end

                tid = Threads.threadid()
                brow_lo = (trow - 1) * coarse_tile_blocks + 1
                brow_hi = min(trow * coarse_tile_blocks, nblk)
                bcol_lo = (tcol - 1) * coarse_tile_blocks + 1
                bcol_hi = min(tcol * coarse_tile_blocks, nblk)

                if trow == tcol
                    # Diagonal macrotile: compute each diagonal block, then the
                    # already-dependent off-diagonal blocks in the same block row.
                    for brow = brow_hi:-1:brow_lo
                        potri2_bd!(X, brow, bs_col, Wwrk[tid], bwrk[tid], xwrk[tid])
                        for bcol = brow-1:-1:brow_lo
                            potri2_bo!(X, brow, bcol, bs_col, bs_row, Wwrk[tid])
                        end
                    end
                else
                    # Strictly off-diagonal macrotile: all bcol blocks are to the
                    # left of all brow blocks, so brow > bcol throughout the tile.
                    for brow = brow_hi:-1:brow_lo
                        for bcol = bcol_hi:-1:bcol_lo
                            potri2_bo!(X, brow, bcol, bs_col, bs_row, Wwrk[tid])
                        end
                    end
                end
            end
        end
    else
        throw(ArgumentError("schedule must be :coarse_tiled or :anti_diagonal"))
    end

    X .= Hermitian(X, :L)
    return X
end
