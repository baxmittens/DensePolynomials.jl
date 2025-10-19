
using DensePolynomials
import DensePolynomials: DensePoly, coordinates, evaluate, fast_evaluate
using StaticArrays


keywords = ["horner", "fast_evaluate", "evaluate", "deg", "diff", "add!"]
excludelist = ["Domain", "PolynomialForm", "DifferentialForm"]
res = Dict{String,Set{Array{Any}}}()
str1 = joinpath(dirname(pathof(DensePolynomials)), "..", "test", "precompile", "precompile_DensePolynomials_header.jl")
str2 = joinpath(dirname(pathof(DensePolynomials)), "..", "test", "precompile", "precompile_DensePolynomials_HL.jl")


function add_types!(res,str,keywords)
open(str, "r") do io
	while !eof(io)
		tmpstr = readline(io)
		if contains(tmpstr,"precompile")
			ks = map(x->contains(tmpstr,x),keywords)
			if any(ks)
				tmpstr = replace(tmpstr,"precompile(","")
				tmpstr = tmpstr[1:end-1]
				tupl = parse(tmpstr)
				tar = tupl.args[3:end]
				if all(map(y->all(map(x->!contains(string(x),y),tar)),excludelist))
					k = keywords[ks][1]
					if haskey(res,k)
						push!(res[k],tar)
					else
						tmpar = Set{Array{Any}}()
						push!(tmpar,tar)
						res[k] = tmpar
					end
				end
			end
		end
	end
end
end

add_types!(res,str1,keywords)
add_types!(res,str2,keywords)

getval(::Type{Val{N}}) where {N} = N
getT1(::Main.DensePolynomials.DensePoly{M,T1}) where {M,T1} = T1
getM(::Main.DensePolynomials.DensePoly{M,T1}) where {M,T1} = M

max_k = 2

@info "evaluate horner rules"

for _res in res["horner"]
	for k = 1:max_k
		valm = eval(_res[1].args[2])
		T1 = eval(_res[2].args[2])
		p = DensePoly{getval(valm),T1}(k)
		for i = 1:length(p.c)
			p.c[i] = one(T1)
		end

		if _res[3].args[1] == :Array
			_ones = ones(eval(_res[3].args[2]),getval(valm))
		else
			_ones = ones(eval(_res[3]))
		end
		
		println("DensePolynomials.horner_$k($valm,$(typeof(p.c)),$(typeof(_ones)))")
		f = eval(Meta.parse("DensePolynomials.horner_$k"))
		f(valm, p.c, _ones)
	end
end

@info "fast_evaluate poly@poly inner"

for _res in res["fast_evaluate"]#
	if typeof(eval(_res[1].args[2])) == DataType
		for k = 1:max_k
			p = eval(_res[2])(k)
			for i = 1:length(p.c)
				p.c[i] = one(getT1(p))
			end

			if _res[3].args[1] == :Array
				_ones = ones(eval(_res[3].args[2]),getM(p))
			else
				_ones = ones(eval(_res[3]))
			end
			println("DensePolynomials.fast_evaluate(Val{$k},$(typeof(p)),$(typeof(_ones)))")
			fast_evaluate(Val{k}, p, _ones)
		end
	end
end

@info "fast_evaluate outer"

for _res in res["fast_evaluate"]
	if typeof(eval(_res[1].args[2])) != DataType
		for k = 1:max_k
			p = eval(_res[1])(k)
			for i = 1:length(p.c)
				p.c[i] = one(getT1(p))
			end	
			if _res[2].args[1] == :Array
				_ones = ones(eval(_res[2].args[2]),getM(p))
			else
				_ones = ones(eval(_res[2]))
			end
			println("DensePolynomials.fast_evaluate($(typeof(p)),$(typeof(_ones)))")
			fast_evaluate(p,_ones)
		end
	end
end


@info "evaluate"

for _res in res["evaluate"]
	
	if _res[1].args[1] == :(DensePolynomials.DensePoly)
		p = eval(_res[1])(max_k)
		p.c[1:end] .= 1
	elseif _res[1].args[1] == :Array
		if _res[1].args[3] == 1
			p = ones(eval(_res[1].args[2]),1)
		elseif _res[1].args[3] == 2
			p = ones(eval(_res[1].args[2]),2,1)
		else
			error()
		end
	else
		p = ones(eval(_res[1]))
	end
	
	if _res[2].args[1] == :Array 
		_ones = ones(eval(_res[2].args[2]),getM(p))
	else
		_ones = ones(eval(_res[2]))
	end

	println("DensePolynomials.evaluate($(typeof(p)),$(typeof(_ones)))")
	evaluate(p,_ones)

end


@info "diff"

for _res in collect(res["diff"])
	if _res[1] == :Int64
	else
		for k = 1:max_k
			p = eval(_res[1])(k)
			for i = 1:length(p.c)
				p.c[i] = one(getT1(p))
			end	
			if typeof(_res[2]) != Symbol && _res[2].args[1] == :Array
				DensePolynomials.diff(p,ones(eval(_res[2].args[2]),getM(p)))
			else
				DensePolynomials.diff(p,one(eval(_res[2])))
			end
		end
	end
end

