# This file is a part of StarAlgebras.jl. License is MIT: https://github.com/JuliaAlgebra/StarAlgebras.jl/blob/main/LICENSE
# Copyright (c) 2021-2025: Marek Kaluba, Benoît Legat

Base.adjoint(a::Union{AlgebraElement,Term}) = star(a)
star(x::Any) = x'

function star(X::AlgebraElement)
    res = star(mstructure(X), coeffs(X))
    return AlgebraElement(res, parent(X))
end

function star(t::Term)
    return Term(
        parent(t),
        star(basis(parent(t)), t.index),
        star(coefficient(t)),
    )
end

star(mstr::MultiplicativeStructure, x) = star(basis(mstr), x)

star(::AbstractBasis, x) = star(x)

function star(b::AbstractBasis, d::SparseCoefficients)
    k = star.(Ref(b), keys(d))
    v = star.(values(d))
    # `star` may not preserve the order of the keys, e.g., it reverses words.
    return sparse_coefficients(k, v, d.isless)
end

function star(b::MappedBasis{T,I}, i::I) where {T,I}
    return b[star(b[i])]
end

function star(b::FixedBasis, i::Integer)
    return b.starof[i]
end

function star(b::FixedBasis{T}, el::T) where {T}
    return b[star(b, b[el])]
end

function star(b::FixedBasis, coeffs::SparseVector)
    nzidcs = b.starof[SparseArrays.nonzeroinds(coeffs)]
    nzvals = star.(SparseArrays.nonzeros(coeffs))

    return SparseVector(length(coeffs), nzidcs, nzvals)
end

# Symmetric reads diagonal entries with symmetric and mirrors off-diagonal
# entries with transpose. Treat terms and algebra elements as scalars.
function LinearAlgebra.symmetric_type(T::Type{<:Union{Term,AlgebraElement}})
    return T
end

function LinearAlgebra.symmetric(x::Union{Term,AlgebraElement}, ::Symbol)
    return x
end

function LinearAlgebra.transpose(x::Union{Term,AlgebraElement})
    return x
end
