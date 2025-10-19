
#using ..TypeDefs

function evaluate(p::DensePoly{M1,T1}, x::AbstractVector{DensePoly{M2,T2}}) where {M1,M2,T1<:Number,T2<:Number}
	 return fast_evaluate(p,x)
end

function evaluate(p::DensePoly{M,T1}, x::AbstractVector{T2}) where {M,T1<:Number,T2<:Number}
	 return fast_evaluate(p,x)
end


function _unroll_eval(N::Int)
	lines = Vector{Expr}(undef, N)
	for i = 1:N
		lines[i] = quote
			$(Symbol("res_$i")) = fast_evaluate(a[$i],x)
		end
	end
	newctpl = Expr(:tuple,map(i->Symbol("res_$i"),1:N)...)
	push!(lines,
	quote
		tpl = $(newctpl)
	end)
	return Expr(:block,lines...)
end

precompile(_unroll_eval,(Int,))


#@generated function evaluate{T1,T2<:Number,NN,M}(a::SVector{NN,DensePoly{M,T1}}, x::SVector{M,T2})
@generated function evaluate(a::SVector{NN,DensePoly{M1,T1}}, x::SVector{M2,T2}) where {T1,T2<:Number,NN,M1,M2}
	 # @FIX "x" is boxed, see issue #15276
	 # return map(aa->evaluate(aa,x), a)
	 # workaround
	loop = _unroll_eval(NN)
	return quote
		RES_T = promote_type(T1,T2)
		$(loop)
		return SVector{NN,RES_T}(tpl)
	end
end


#@generated function evaluate{T1,T2<:Number,NN,MM,M,NNtimesMM}(a::SMatrix{NN,MM,DensePoly{NN,T1},NNtimesMM}, x::SVector{M,T2})
@generated function evaluate(a::SMatrix{NN,MM,DensePoly{M,T1},NNtimesMM}, x::SVector{M,T2}) where {T1,T2<:Number,NN,MM,M,NNtimesMM}
	 # @FIX "x" is boxed, see issue #15276
	# return map(aa->evaluate(aa,x), a)
	# workaround
	loop = _unroll_eval(NNtimesMM)
	return quote
		RES_T = promote_type(T1,T2)
		$(loop)
		return SMatrix{NN,MM,RES_T,NNtimesMM}(tpl)
	end
end

@generated function evaluate(a::Array{DensePoly{M,T1},K}, x::SVector{M,T2}) where {T1,T2<:Number,K,M}
	 RES_T = promote_type(T1,T2)
	 return quote
		  res = similar(a,$RES_T)
		  for i = 1:length(a)
				res[i] = $(fast_evaluate)(a[i],x)
		  end
		  return res
	 end
end

@generated function evaluate(a::Array{DensePoly{M1,T1},K}, x::SVector{M,DensePoly{M2,T2}}) where {M1,M2,T1,T2,K,M}



	 RES_T = DensePoly{M2,promote_type(T1,T2)}
	 return quote
		  res = similar(a,$RES_T)
		  for i = 1:length(a)
				res[i] = $(fast_evaluate)(a[i],x)
		  end
		  return res
	 end
end

@generated function evaluate(a::SVector{NN,DensePoly{M1,T1}}, x::SVector{M1,DensePoly{M2,T2}}) where {NN,M1,M2,T1,T2}
	# @FIX "x" is boxed, see issue #15276
	# return map(aa->evaluate(aa,x), a)
	# workaround
	loop = _unroll_eval(NN)
	return quote
		 RES_T = DensePoly{M2,promote_type(T1,T2)}
		 $(loop)
		 return SVector{NN,RES_T}(tpl)
	end
end

function fill_coeffs(c::Vector{T}, d::Int, r::Int, nvals::Int) where T<:Real
	  o = fast_binomial(d+r,r)-fast_binomial(d+r-1,r)
	  cc = Matrix{T}(nvals, o)
	  for j = 1:o
			 @inbounds cj = c[j]
			 @simd for i = 1:nvals
					 @inbounds cc[i,j] = cj
			 end
	  end
	  return cc
end

function fill_coeffs(::Type{DensePoly{M,T}}, c::Vector{T}, d::Int, r::Int, nvals::Int) where {M,T<:Number}
	  o = fast_binomial(d+r,r)-fast_binomial(d+r-1,r)
	  cc = Matrix{DensePoly{M,T}}(nvals, o)
	  for j = 1:o
			 @inbounds cj = c[j]
			 @simd for i = 1:nvals
					 p = DensePoly{M,T}(d,0)
					 p.c[1] = cj
					 @inbounds cc[i,j] = p
			 end
	  end
	  return cc
end

function polynomial_value(m::Int, o::Int,c::Array{T, 1},x::Vector{AbstractVector}) where T<:Number
	  nvals = length(x)
	  f = zeros(Int,m)
	  p = zeros(T, nvals)
	  uno = one(T)
	  v = ones(T,nvals)
	  @simd for i = eachindex(p)
			 @inbounds p[i] += c[1]
	  end
	  for j = 2:o
		  unsafe_mono_next_grlex!(f,m)
		  cj = c[j]
		  if abs(cj) < 1e-16
				fill!(v,uno)
				for k = 1:nvals
					 for i = 1:N
							@inbounds v[k] *= x[k][i]^f[i]
					 end
				end
				@simd for i = eachindex(p)
					 @inbounds p[i] += cj*v[i]
				end
		  end
	  end
	  return p
end

function polynomial_value_horner_rule(p::DensePoly{N,T}, xstat::Vector{SVector{N,T}}) where {T<:Number, N}
	 return polynomial_value_horner_rule(p.m,p.k,p.o,p.c,x)
end

function polynomial_value_horner_rule(m::Int, k::Int, o::Int, c::Array{T, 1}, xstat::Vector{SVector{N,T}}) where {T<:Number, N}
	 nvals = length(xstat)
	 f = zeros(I, m)
	 f[1] = k
	 u = fill_coeffs(c,m,k,nvals)
	 mono_rank = o
	 mm = m-1
	  r = k
	  tz_offs = zero(I)
	  for d_rev = 0:mm
			 d = m - d_rev
			 i = d_rev + 1
			 m_offs = monomial_offset(r,m,i)
			 offs = m_offs + tz_offs
			 for _ = 1:fast_binomial(d+r-2,d-1)
					 mind = mono_rank-offs
					 @simd for j = 1:nvals
							@inbounds u[j,mind] += c[mono_rank] * xstat[j][i]
					 end
					 unsafe_mono_last_grlex!(f,m)
					 mono_rank -= 1
			 end
			 if d > 1; tz_offs += trailing_zero_offset(r,m,i+1); end
	  end
	 for r_rev = 1:(k-1)
		  r = k - r_rev
		  tz_offs = zero(I)
		  for d_rev = 0:mm
				d = m - d_rev
				i = d_rev + 1
				m_offs = monomial_offset(r,m,i)
				offs = m_offs + tz_offs
				for _ = 1:fast_binomial(d+r-2,d-1)
					 mind = mono_rank-offs
							@simd for j = 1:nvals
								  @inbounds u[j,mind] += u[j,mono_rank] * xstat[j][i]
							end
					  unsafe_mono_last_grlex!(f,m)
					  mono_rank -= 1
				end
				if d > 1; tz_offs += trailing_zero_offset(r,m,i+1); end
		  end
	 end
	 return u[:,1]
end

function polynomial_value_horner_rule(p::DensePoly{N,T}, xstat::Vector{SVector{N,DensePoly{N,T}}}) where {T<:Number, N}
	 return polynomial_value_horner_rule(p.m,p.k,p.o,p.c,x)
end

function polynomial_value_horner_rule(m::Int, k::Int, o::Int, c::Array{T, 1},xstat::Vector{SVector{N,DensePoly{N,T}}}) where {T<:Number, N}
	  nvals = length(xstat)
	  f = zeros(I, m)
	  f[1] = k
	  u = fill_coeffs(DensePoly{T,I},c,m,k,nvals)
	  mono_rank = o
	  mm = m-1
	  r = k
	  tz_offs = zero(I)
	  for d_rev = 0:mm
			 d = m - d_rev
			 i = d_rev + 1
			 m_offs = monomial_offset(r,m,i)
			 offs = m_offs + tz_offs
			 for _ = 1:fast_binomial(d+r-2,d-1)
					 mind = mono_rank-offs
					 @simd for j = 1:nvals
							fac = xstat[j][i] * c[mono_rank]
							uj = u[j,mind]
							@inbounds u[j,mind] = uj + fac
					 end
					 unsafe_mono_last_grlex!(f,m)
					 mono_rank -= 1
			 end
			 if d > 1; tz_offs += trailing_zero_offset(r,m,i+1); end
	  end
	  for r_rev = 1:(k-1)
			 r = k - r_rev
			 tz_offs = zero(I)
			 for d_rev = 0:mm
					 d = m - d_rev
					 i = d_rev + 1
					 m_offs = monomial_offset(r,m,i)
					 offs = m_offs + tz_offs
					 for _ = 1:fast_binomial(d+r-2,d-1)
							mind = mono_rank-offs
							@simd for j = 1:nvals
								  @inbounds u[j,mind] += u[j,mono_rank] * xstat[j][i]
							end
							unsafe_mono_last_grlex!(f,m)
							mono_rank -= 1
					 end
					 if d > 1; tz_offs += trailing_zero_offset(r,m,i+1); end
			 end
	  end
	  return u[:,1]
end
