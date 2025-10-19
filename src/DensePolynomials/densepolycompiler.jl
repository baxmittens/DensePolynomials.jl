function generate_evaluate_scalar(max_m::Int,max_k::Int)
	 str = "@noinline function fast_evaluate(p::DensePoly{M,T1},x::AbstractVector{T2}) where {M,T1<:Number,T2<:Number}\n"
	#str *= "print(\"c\") \n"
	 str *= "c = p.c \n"
	 str *= "k = p.k \n"
	 str *= "if k == 0 || M == 0 \n"
	 str *= "return p.c[1] \n"
	 for k = 1:max_k
		  str *= "elseif k == $k \n"
		  str*="  return horner_$(k)(Val{M},c,x)\n"
		  end
	 str *= "else\n"
	 #str *= "return zero(promote_type(T1,T2))\n"
	 str *= "  error(\"Poly k cannot be greater than $max_k\")\n"
	 str *= "end \n"
	 str *= "end \n"
	 return str
end

function generate_evaluate_poly(m::Int,max_k::Int)
	 str = "function fast_evaluate(p::DensePoly{$m,T1},x::AbstractVector{DensePoly{M,T2}}) where {M,T1<:Number,T2<:Number}\n"
	 #str = "function fast_evaluate(p::DensePoly{$m,T1},x::AbstractVector{DensePoly{M,T1}}) where {M,T1<:Number}\n"
	#str *= "print(\"c\") \n"

	 str *= "c = p.c \n"
	 str *= "k = p.k \n"
	 str *= "if k == 0 || $m == 0\n"
	 str *= "return DensePoly{M,promote_type(T1,T2)}(0,p.c) \n"
	 #for k = 1:max_k
		  #str *= "elseif k == $k \n"
		  str *= "elseif 0<k<=$max_k \n"
		  str*="  return fast_evaluate(Val{k},p,x)::DensePoly{M,promote_type(T1,T2)}\n"
	 #end
	 str *= "else\n"
	 #str *= "return DensePoly{M,T2}(0)\n"
	 str *= "  error(\"Poly k cannot be greater than $max_k\")\n"
	 str *= "end \n"
	 str *= "end \n"
	 return str
end

function generate_fast_evaluate_poly_k(m::Int,k::Int)
	str = "function fast_evaluate(::Type{Val{$k}}, p::DensePoly{$m,T1},x::AbstractVector{DensePoly{M,T2}}) where {M,T1<:Number, T2<:Number}\n"
	str*="  return horner_$k(Val{$m},p.c,x)\n"
	str *= "end \n"
	return str
end

function generate_horner_rule(m::Int, k::Int)
	 f = zeros(Int, m)
	 f[1] = k
	 o = fast_binomial(m+k,k)
	 _o = o-fast_binomial(m+k-1,k)
	 u = Vector{String}(undef,_o)
	 p = Vector{String}(undef,_o)
	 for i = 1:_o
		  u[i] = "c[$i]"
		  p[i] = "p_$(_o-i+1)"
	 end
	 mono_rank = o
	 mm = m-1
	  r = k
	  tz_offs = zero(Int)
	  for d_rev = 0:mm
			 d = m - d_rev
			 i = d_rev + 1
			 m_offs = monomial_offset(r,m,i)
			 offs = m_offs + tz_offs
			 for _ = 1:fast_binomial(d+r-2,d-1)
					 mind = mono_rank-offs
					 umind = u[mind]
					 #u[mind] = "$umind + c[$mono_rank] * x[$i]"
					 u[mind] = "$umind + c[$mono_rank] * x_$i"
					 unsafe_mono_last_grlex!(f,m)
					 mono_rank -= 1
			 end
			 if d > 1; tz_offs += trailing_zero_offset(r,m,i+1); end
	  end
	 for r_rev = 1:(k-1)
		  r = k - r_rev
		  tz_offs = zero(Int)
		  for d_rev = 0:mm
				d = m - d_rev
				i = d_rev + 1
				m_offs = monomial_offset(r,m,i)
				offs = m_offs + tz_offs
				for _ = 1:fast_binomial(d+r-2,d-1)
					 mind = mono_rank-offs
							umind = u[mind]
							umono = p[mono_rank]
							#u[mind] = "$umind + $umono * x[$i]"
							u[mind] = "$umind + $umono * x_$i"
					  unsafe_mono_last_grlex!(f,m)
					  mono_rank -= 1
				end
				if d > 1; tz_offs += trailing_zero_offset(r,m,i+1); end
		  end
	 end
	 str = ""
	 for i = 1:m
		 str*="x_$i = x[$i]\n"
	 end
	 for i = _o:-1:1
		 str *= "$(p[i]) = $(u[i])\n"
	 end
	 str*="return p_$(_o)"
	 return str
end

macro generate_evaluate_schemes_scalar(max_m::Int,max_k::Int)
	 eval(Meta.parse(generate_evaluate_scalar(max_m,max_k)))
end

macro generate_fast_evaluate_schemes_poly(max_m::Int,max_k::Int)
	 for m = 1:max_m
		for k = 1:max_k
			 eval(Meta.parse(generate_fast_evaluate_poly_k(m,k)))
		end
	end
	#eval(Meta.parse(generate_evaluate_poly(max_m,max_k)))
end

macro generate_evaluate_schemes_poly(max_m::Int,max_k::Int)
	 for m = 1:max_m
		 eval(Meta.parse(generate_evaluate_poly(m,max_k)))
	end
end



macro generate_horner_rules(max_m::Int,max_k::Int)
	 #funmat = Matrix{Function}(max_m,max_k+1)
	 for m = 1:max_m
		  for k = 1:max_k
				eval(Meta.parse("function horner_$(k)(::Type{Val{$m}},c::AbstractVector,x::AbstractVector); $(generate_horner_rule(m,k)); end"))
		  end
	 end
end

@info "Generating polynomial rules"
@time begin
	@generate_horner_rules(5,15)
end
@time begin
	@generate_evaluate_schemes_scalar(5,15)
end
@time begin
	@generate_fast_evaluate_schemes_poly(5,15)
	@generate_evaluate_schemes_poly(5,15)
end
