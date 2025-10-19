
function add!(res::DensePoly{M,T}, p::DensePoly{M,T},q::DensePoly{M,T}) where {M,T<:Number}
	 if p.k >= q.k
		  k = p.k
		  _k = q.k
		  c = p.c
		  _c = q.c
		  o = p.o
		  _o = q.o
	 else
		  k = q.k
		  _k = p.k
		  c = q.c
		  _c = p.c
		  o = q.o
		  _o = p.o
	 end
	@assert res.o >= o
	  c_res = res.c
	  @simd for i = 1:_o
			 @inbounds c_res[i] = _c[i] + c[i]
	  end
	  @simd for i = _o+1:o
			 @inbounds c_res[i] = c[i]
	  end
	  return nothing
end

function add!(res::DensePoly{M,T}, p::DensePoly{M,T}, s::Float64) where {M,T<:Number}
	 error()
	 res += s*p
end

function (+)(p::DensePoly{M,T},q::DensePoly{M,T}) where {M,T<:Number}
	if p.k >= q.k
		  k = p.k
	 else
		  k = q.k
	 end
	res = DensePoly{M,T}(k)
	add!(res, p, q)
	return res
end

import Base.deepcopy
deepcopy(p::DensePoly{M,T}) where {M,T<:Number} = DensePoly{M,T}(p.k, copy(p.c))

@generated function (+)(p::DensePoly{M,T1},c::T2) where {M,T1<:Number,T2<:Number}
	 RES_T = promote_type(T1,T2)
	 return quote
		  p_res = DensePoly{M,$RES_T}(p.k,copy(convert(Vector{$RES_T},p.c)))
		  p_res.c[1] += c
		  return p_res
	 end
end

function (+)(c::T1,p::DensePoly{M,T2}) where {M,T1<:Number,T2<:Number}
  return +(p,c)
end

#@FIX statically calculate restype
@generated function (-)(p::DensePoly{M,T1},q::DensePoly{M,T2}) where {M,T1,T2}
	 RES_T = promote_type(T1,T2)
	 return quote
		  if p.k >= q.k
				retp = DensePoly{$M,$RES_T}(p.k,copy(convert(Vector{$RES_T},p.c)))
				@inbounds @simd for i = 1:q.o
					 retp.c[i] -= q.c[i]
				end
				return retp
		  else
				retp = DensePoly{$M,$RES_T}(q.k,-one($RES_T).*copy(q.c))
				@inbounds @simd for i = 1:p.o
					 retp.c[i] += p.c[i]
				end
				return retp
		  end
	 end
end

@generated function (-)(p::DensePoly{M,T1}, c::T2) where {M,T1<:Number,T2<:Number}
	 RES_T = promote_type(T1,T2)
	 return quote
		  p_res = DensePoly{M,$RES_T}(p.k,convert(Vector{$RES_T},p.c))
		  p_res.c[1] -= c
		  return p_res
	 end
end

function (-)(c::T2, p::DensePoly{M,T1}) where {M,T1<:Number,T2<:Number}
	 return -one(T2) * p + c
end

function (*)(p::DensePoly{M,T1},q::DensePoly{M,T2}) where {M,T1,T2}
	 T = promote_type(T1,T2)
	 k = p.k+q.k
	 m = M
	 nm = fast_binomial(m+k,k)
	 sero = zero(T)
	 f  = Vector{Int}(undef,m)
	 f1 = zeros(Int,m)
	 f2 = zeros(Int,m)
	 c  = zeros(T,nm)
	 @inbounds for j = 1:q.o
		  for i = 1:p.o
				for k = 1:m
					 f[k] = f1[k] + f2[k]
				end
				idx = mono_rank_grlex(m, f)
				c[idx] += p.c[i] * q.c[j]
				unsafe_mono_next_grlex!(f2, m)
		  end
		  unsafe_mono_next_grlex!(f1, m)
		  fill!(f2,sero)
	 end
	 return DensePoly{M,T}(sum(f),c)
end


function _unroll_poly_times_vector(N::Int)
	lines = Vector{Expr}(undef,N)
	for i = 1:N
		lines[i] = quote
			$(Symbol("res_$i")) = p*q[$i]
		end
	end
	newctpl = Expr(:tuple,map(i->Symbol("res_$i"),1:N)...)
	push!(lines,
	quote
		tpl = $(newctpl)
	end)
	return Expr(:block,lines...)
end

@generated function (*)(p::DensePoly{M,T1},q::SVector{N,T2}) where {M,T1,T2,N}
	loop = _unroll_poly_times_vector(N)
	return quote
		$(loop)
		return SVector(tpl)
	end
end

function (*)(p::DensePoly{M,T1},q::Vector{T2}) where {M,T1,T2<:Number}
	 return map((pp,qq)->pp*qq,q,repeated(p,length(q)))
end

function (*)(p::DensePoly{M,T1},q::Vector{DensePoly{M,T2}}) where {M,T1,T2}
	 return map((pp,qq)->pp*qq,q,repeated(p,length(q)))
end

(*)(q::AbstractVector{DensePoly{M,T2}},p::DensePoly{M,T1}) where {M,T1,T2} = *(p,q)

function mul!(p_res::DensePoly{M,T1},p::DensePoly{M,T1}, c::T2) where {M,T1<:Number,T2<:Number}
	  @assert p_res.k == p.k
	  T = promote_type(T1,T2)
	  @simd for i = 1:p.o
			 @inbounds p_res.c[i] = c*p.c[i]
	  end
	  return nothing
end

function (*)(p::DensePoly{M,T1}, c::T2) where {M,T1<:Number,T2<:Number}
	  T = promote_type(T1,T2)
	  p_res = DensePoly{M,T}(p.k)
	  @simd for i = 1:p.o
			 @inbounds p_res.c[i] = c*p.c[i]
	  end
	  return p_res
end

function (*)(c::T1, p::DensePoly{M,T2}) where {M,T1<:Number,T2<:Number}
	 return p*c
end

function (/)(p::DensePoly{M,T1},c::T2) where {M,T1<:Number,T2<:Number}
	 pp = deepcopy(p)
	 @inbounds @simd for i = 1:p.o
		  pp.c[i] = p.c[i]/c
	 end
	 return pp
end

function (^)(p::DensePoly{M,T}, j::Integer) where {M,T<:Number}
	 if j == 0
		  return one(DensePoly{M,T})
	 elseif j == 1
		  return deepcopy(p)
	 else
		  return foldl(*,[p for i = 1:j])
	 end
	 return p
end


#@FIX fix diff2 or diff3 for speedup
function diff(p::DensePoly{M,T},n::Int) where {M,T<:Real}
	 k = p.k
	 nαs_old = fast_binomial(M+k,M)
	 nαs_new = nαs_old - fast_binomial(M+k-1,k)
	 c = zeros(T,nαs_new)
	 f = zeros(Int,M)
	 f[1] = k
	 for i = 0:nαs_old-1
		  mono_rank = nαs_old - i
		  if f[n] > 0
				f[n] -= 1
				rank = mono_rank_grlex(M,f)
				c[rank] += (f[n]+1)*p.c[mono_rank]
				f[n] += 1
		  end
		  unsafe_mono_last_grlex!(f,M)
	 end
	 return DensePoly{M,T}(k-1,c)
end

function diff2(p::DensePoly{M,T},n::Int) where {M,T<:Real}
	 k = p.k
	 nαs_old = fast_binomial(M+k,M)
	 nαs_new = nαs_old - fast_binomial(M+k-1,k)
	 c = zeros(T,nαs_new)
	 f = zeros(Int,M)
	 f[1] = k
	 for i = 0:nαs_old-1
		  mono_rank = nαs_old - i
		  if f[n] > 0
				sumα = sum(f)
				f[n] -= 1
				offset = fast_binomial(sumα+M-1,sumα)
				if n>1
					 offset -= n + sumα - f[1] - 2
				end
				c[mono_rank-offset] += (f[n]+1)*p.c[mono_rank]
				f[n] += 1
		  end
		  unsafe_mono_last_grlex!(f,M)
	 end
	 return DensePoly{M,T}(k-1,c)
end

function diff3(p::DensePoly{M,T},n::Int) where {M,T<:Real}
	 k = p.k
	 nαs_old = fast_binomial(M+k,M)
	 nαs_new = nαs_old - fast_binomial(M+k-1,k)
	 c = zeros(T,nαs_new)
	 f = zeros(Int,M)
	 f[1] = k
	 mono_rank = nαs_old
	 @inbounds for r_rev = 0:k-1
		  r = k - r_rev
		  @inbounds for i = 1:fast_binomial(M+r-1,M)
				if f[n] > 0
					 f[n] -= 1
					 offset::Int = fast_binomial(r+M-1,r) - (n>1) * ( n + r - f[1] - 2 )
					 c[mono_rank-offset] += (f[n]+1)*p.c[mono_rank]
					 f[n] += 1
				end
				mono_rank -= 1
				unsafe_mono_last_grlex!(f,M)
		  end
	 end
	 return DensePoly{M,T}(k-1,c)
end

diff(f::DensePoly{N,T}, wrt::AbstractVector{Int}) where {N,T} = DensePoly{N,T}[diff(f,x) for x in wrt]

diff(f::Vector{DensePoly{N,T}}, wrt::AbstractVector{Int}) where {N,T} = permutedims(hcat(Vector{DensePoly{N,T}}[diff(ff,wrt) for ff in f]...), [2,1])

function _diff_unroll_code(N::Int,K::Int)
	str = "begin \n "
	ctr = 0
	for k = 1:K
		  str *= "xx = wrt[$k]\n"
		for n = 1:N
				ctr += 1
				str *= "ff = f[$n]\n"
			str *= "res_$ctr = diff(ff,xx)\n"
		end
	end

	tplstr = "("
	for ctr = 1:(N*K)
		tplstr *= "res_$ctr"
		if ctr < (N*K)
			tplstr *= ", "
		else
			tplstr *= ")"
		end
	end
	str *= "res_tpl = " * tplstr * "\n end\n"
	return Meta.parse(str)
end

@generated function diff(f::SVector{N,DensePoly{K,T}}, wrt::SVector{K,Int}) where {T,N,K}
	 NtimesK = N*K
	cde = _diff_unroll_code(N,K)
	 return quote
		$(cde)
		  return SMatrix{N,K,DensePoly{K,T},$NtimesK}(res_tpl)
	 end
end

import Base.adjoint
function adjoint(p::DensePoly{M,T}) where {M,T}
	return p
end
