module DensePolynomials

const FEUInt = Int64
const FEComputeFloat = Float64
const FEBasisFloat = BigFloat
const FEFloat = FEComputeFloat
const FEInt = Int
const FESmInt = Int16
const FESmUInt = UInt16

import Base: *, +, ^, /, -, size, show, string, convert, showcompact, transpose
import StaticArrays: SVector, SMatrix
#import ..evaluate, ..deg, ..diff

unicode_superscripts = Dict{Int,String}(

    1=>transcode(String,Array{UInt32}([0xB9])),
    2=>transcode(String,Array{UInt32}([0xB2])),
    3=>transcode(String,Array{UInt32}([0xB3])),
    4=>transcode(String,Array{UInt32}([0x2074])),
    5=>transcode(String,Array{UInt32}([0x2075])),
    6=>transcode(String,Array{UInt32}([0x2076])),
    7=>transcode(String,Array{UInt32}([0x2077])),
    8=>transcode(String,Array{UInt32}([0x2078])),
    9=>transcode(String,Array{UInt32}([0x2079])),
    0=>transcode(String,Array{UInt32}([0x2070])),
    )

unicode_subscripts = Dict{Int,String}(

    1=>transcode(String,Array{UInt32}([0x2081])),
    2=>transcode(String,Array{UInt32}([0x2082])),
    3=>transcode(String,Array{UInt32}([0x2083])),
    4=>transcode(String,Array{UInt32}([0x2084])),
    5=>transcode(String,Array{UInt32}([0x2085])),
    6=>transcode(String,Array{UInt32}([0x2086])),
    7=>transcode(String,Array{UInt32}([0x2087])),
    8=>transcode(String,Array{UInt32}([0x2088])),
    9=>transcode(String,Array{UInt32}([0x2089])),
    0=>transcode(String,Array{UInt32}([0x2080])),
    )

function get_unicode_superscript(ss::String)
    ret = ""
    for substr in ss
        ret *= unicode_superscripts[parse(Int,substr)]
    end
    return ret
end

function get_unicode_subscript(ss::String)
    ret = ""
    for substr in ss
        ret *= unicode_subscripts[parse(Int,substr)]
    end
    return ret
end

include("./DensePolynomials/fastbinomials.jl")

struct DensePoly{M,T<:Number}
    k::Int
    o::Int
    c::Vector{T}
    function DensePoly{M,T}(k::Int) where {M,T<:Number}
        (k, o, c) = _set_ppoly(T, M, k)
        return new(k, o, c)
    end
    function DensePoly{M,T}(k::Int, c::Vector{T}) where {M,T<:Number}
        (k, o, c) = _set_ppoly(c, M, k)
        return new(k, o, c)
    end
end

function _set_ppoly(::Type{T}, m::Int, k::Int) where T<:Number
    o = fast_binomial(m+k, k)
    c = zeros(T,o)
    (k, o, c)
end

function _set_ppoly(c::Vector{T}, m::Int, k::Int) where T<:Number
    o = fast_binomial(m+k, k)
    (k, o, c)
end

transpose(p::DensePoly) = p


include("./DensePolynomials/mono.jl")
include("./DensePolynomials/printdensepoly.jl")
include("./DensePolynomials/utils.jl")
include("./DensePolynomials/operators.jl")
include("./DensePolynomials/densepolyevaluate.jl")
include("./DensePolynomials/densepolycompiler.jl")


end #module DensePolynomials
