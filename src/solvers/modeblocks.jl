# A mode-diagonal block may already occupy dense storage because symbolic
# elimination promotes it later. Address both representations with one rule.
@inline tilecol(A, c, s) = size(A, 2) == size(A, 1) ? c : c - s + 1
@inline tileget(A, i, j, s) = @inbounds A[i, tilecol(A, j, s)]
@inline function tileset!(A, v, i, j, s)
    @inbounds A[i, tilecol(A, j, s)] = v
end

function factormodes!(F, D, piv, R, k, ::ScalarModes)
    @inbounds for i in 1:size(D, 1)
        d = checkpivot(F, dvalue(D, i), k)
        D[1 + (i - 1)*dstride(D)] = d
        R[i, k] = reciprocal(d)
    end
end
function factormodes!(F, D, piv, R, k, l::PairedModes)
    @inbounds for t in eachindex(l.starts)
        s = l.starts[t]
        w = l.widths[t]
        if w == 1
            d = checkpivot(F, tileget(D, s, s, s), k)
            tileset!(D, d, s, s, s)
            R[s, k] = reciprocal(d)
            piv[s] = s
        else
            a = tileget(D, s, s, s)
            b = tileget(D, s, s + 1, s)
            c = tileget(D, s + 1, s, s)
            d = tileget(D, s + 1, s + 1, s)
            swap = abs(real(c)) + abs(imag(c)) > abs(real(a)) + abs(imag(a))
            if swap
                a, c = c, a
                b, d = d, b
            end
            a = checkpivot(F, a, k)
            ra = reciprocal(a)
            c = divide(c, a, ra)
            d = checkpivot(F, d - c*b, k)
            tileset!(D, a, s, s, s)
            tileset!(D, b, s, s + 1, s)
            tileset!(D, c, s + 1, s, s)
            tileset!(D, d, s + 1, s + 1, s)
            piv[s] = swap ? s + 1 : s
            piv[s + 1] = s + 1
            R[s, k] = ra
            R[s + 1, k] = reciprocal(d)
        end
    end
end
function rightmodes!(L, D, diagonal, piv, R, k, ::ScalarModes)
    m = size(D, 1)
    if diagonal
        s = dstride(L)
        @inbounds for j in 1:m
            L[1 + (j - 1)*s] = divide(L[1 + (j - 1)*s], dvalue(D, j), R[j, k])
        end
    else
        @inbounds for j in 1:m, i in 1:size(L, 1)
            L[i, j] = divide(L[i, j], dvalue(D, j), R[j, k])
        end
    end
end
function rightmodes!(L, D, diagonal, piv, R, k, l::PairedModes)
    m = size(D, 1)
    @inbounds for t in eachindex(l.starts)
        s = l.starts[t]
        w = l.widths[t]
        rows = diagonal ? (s:s + w - 1) : (1:size(L, 1))
        a = tileget(D, s, s, s)
        if w == 1
            for i in rows
                panelset!(L, diagonal, divide(panelget(L, diagonal, i, s, s), a, R[s, k]),
                    i, s, s)
            end
        else
            b = tileget(D, s, s + 1, s)
            c = tileget(D, s + 1, s, s)
            d = tileget(D, s + 1, s + 1, s)
            for i in rows
                x = divide(panelget(L, diagonal, i, s, s), a, R[s, k])
                y = divide(panelget(L, diagonal, i, s + 1, s) - x*b, d, R[s + 1, k])
                x -= y*c
                if piv[s] != s
                    x, y = y, x
                end
                panelset!(L, diagonal, x, i, s, s)
                panelset!(L, diagonal, y, i, s + 1, s)
            end
        end
    end
end
@inline observe(peak, A, diagonal, ::ScalarModes) = observe(peak, A, diagonal)
function observe(peak, A, diagonal, l::PairedModes)
    diagonal || return observe(peak, A, false)
    @inbounds for t in eachindex(l.starts)
        s = l.starts[t]
        w = l.widths[t]
        for j in s:s + w - 1, i in s:s + w - 1
            peak = growth(peak, tileget(A, i, j, s))
        end
    end
    peak
end
@inline update!(C, L, U, ld, ud, small, peak, ::ScalarModes) = update!(C, L, U, ld, ud,
    small, peak)
function update!(C, L, U, ld, ud, small, peak, l::PairedModes)
    !ld && !ud && return update!(C, L, U, false, false, small, peak)
    m = size(C, 1)
    @inbounds for t in eachindex(l.starts)
        s = l.starts[t]
        w = l.widths[t]
        tile = s:s + w - 1
        rows = ld ? tile : (1:size(C, 1))
        cols = ud ? tile : (1:size(C, 2))
        for j in cols, i in rows
            v = zero(eltype(C))
            for q in tile
                a = ld ? tileget(L, i, q, s) : L[i, q]
                b = ud ? tileget(U, q, j, s) : U[q, j]
                v += a*b
            end
            if ld && ud
                v = tileget(C, i, j, s) - v
                tileset!(C, v, i, j, s)
            else
                v = C[i, j] - v
                C[i, j] = v
            end
            peak = growth(peak, v)
        end
    end
    peak
end
@inline blocksubtract!(Y, M, X, diagonal, transposed, small, ::ScalarModes)=
    blocksubtract!(Y, M, X, diagonal, transposed, small)
@inline function blocksubtract!(Y, M, X, diagonal, transposed, small, l::PairedModes)
    diagonal || return blocksubtract!(Y, M, X, false, transposed, small)
    @inbounds for j in 1:size(X, 2), t in eachindex(l.starts)
        s = l.starts[t]
        w = l.widths[t]
        for i in s:s + w - 1
            v = zero(eltype(Y))
            for q in s:s + w - 1
                v += (transposed ? tileget(M, q, i, s) : tileget(M, i, q, s))*X[q, j]
            end
            Y[i, j] -= v
        end
    end
end
function solvemodes!(X, D, piv, R, k, transposed, ::ScalarModes)
    @inbounds for j in 1:size(X, 2), i in 1:size(D, 1)
        X[i, j] = divide(X[i, j], dvalue(D, i), R[i, k])
    end
end
function solvemodes!(X, D, piv, R, k, transposed, l::PairedModes)
    @inbounds for j in 1:size(X, 2), t in eachindex(l.starts)
        s = l.starts[t]
        w = l.widths[t]
        a = tileget(D, s, s, s)
        if w == 1
            X[s, j] = divide(X[s, j], a, R[s, k])
        else
            b = tileget(D, s, s + 1, s)
            c = tileget(D, s + 1, s, s)
            d = tileget(D, s + 1, s + 1, s)
            x = X[s, j]
            y = X[s + 1, j]
            if transposed
                x = divide(x, a, R[s, k])
                y = divide(y - b*x, d, R[s + 1, k])
                x -= c*y
                if piv[s] != s
                    x, y = y, x
                end
            else
                if piv[s] != s
                    x, y = y, x
                end
                y = divide(y - c*x, d, R[s + 1, k])
                x = divide(x - b*y, a, R[s, k])
            end
            X[s, j] = x
            X[s + 1, j] = y
        end
    end
end

@inline panelget(A, diagonal, i, j, s) = diagonal ? tileget(A, i, j,
    s) : (@inbounds A[i, j])
@inline function panelset!(A, diagonal, v, i, j, s)
    if diagonal
        tileset!(A, v, i, j, s)
    else
        @inbounds A[i, j] = v
    end
end
