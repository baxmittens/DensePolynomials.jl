deg(p::DensePoly{M,T}) where {M,T<:Number} = return p.k

function deg(p::SVector{DIM,DensePoly{M,T}}) where {DIM,M,T<:Number}
    error()
    return ntuple(i->deg(p[i]),DIM)
end

function coordinates(::Type{DensePoly{N,T}}; with_const=false) where {N,T<:Number}
    n = with_const ? N+1 : N
    vec = Vector{DensePoly{N,T}}(undef,n)
    for i = 1:n
        p = DensePoly{N,T}(1)
        fill!(p.c, zero(T))
        p.c[N+2-i] = one(T)
        vec[i] = p
    end
    return SVector{n,DensePoly{N,T}}(vec)
end

import Base.zero
function zero(::Union{DensePoly{M,T},Type{DensePoly{M,T}}}) where {M,T}
    p = DensePoly{M,T}(0)
    return p
end

import Base.one
function one(::Union{DensePoly{M,T},Type{DensePoly{M,T}}}) where {M,T<:Number}
    p = DensePoly{M,T}(0)
    p.c[1] = one(T)
    return p
end

import Base: flipsign

flipsign(x::DensePoly{N,T1},y::T2) where {N,T1,T2<:Number} = y < zero(T2) ? -x : x

import Base: convert

function convert(::Type{T1}, p::DensePoly{N,T2}) where {N,T1<:Number,T2<:Number}
    @assert p.k == 0 "polynomial must be of order zero. k(p) = $(p.k)"
    return convert(T1,p.c[1])
end

function convert(::Type{DensePoly{N,T1}}, p::DensePoly{N,T2}) where {N,T1<:Number,T2<:Number}
    return DensePoly{N,T1}(p.k,convert(Vector{T1},p.c))
end

nvars(p::DensePoly{N,T}) where {N,T} = N

import Base.promote_rule
promote_rule(::Type{DensePoly{N,T}}, ::Type{DensePoly{N,U}}) where {N,T,U} = DensePoly{N,promote_type(T, U)}
promote_rule(::Type{DensePoly{N,T}}, ::Type{U}) where {N,T,U} = DensePoly{N,promote_type(T, U)}
