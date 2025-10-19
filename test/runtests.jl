using DensePolynomials
import DensePolynomials: DensePoly, coordinates, evaluate
using ProgressMeter

max_d = 3
 max_k = 25
datatypes = [Float64, Int, Rational{Int}, BigFloat]
@info "starting testing"
@time for T1 in datatypes
	@info "T1 = $T1"
	for d in 1:max_d
		@info "d = $d"
		for T2 in datatypes
			@info "T2 = $T2"
			p = DensePoly{d,T1}(0)
			println("evaluate(DensePoly{$d,$T1}(0),ones($T2,$d))")
			evaluate(p,ones(T2,d))
			println("* + -")
			p*one(T1)
			p+one(T1)
			p-one(T1)
			p/one(T1)
			p*p
			p+p
			p-p
			for k in 1:max_k
				p = DensePoly{d,T1}(k)
				for i = 1:length(p.c)
					p.c[i] = one(T1)
				end
				println("DensePolynomials.horner_$k(Val{$d},DensePoly{$d,$T1}($k),ones($T2,$d))")
				eval(Meta.parse("DensePolynomials.horner_$k(Val{$d},$(p.c),$(ones(T2,d)))"))
				println("evaluate(DensePoly{$d,$T1}(4k),ones($T2,$d))")
				evaluate(p,ones(T2,d))
			end
			p = DensePoly{d,T1}(1)
			for M2 in 1:max_d
				x = ones(DensePoly{M2,T1},d)
				println("evaluate($(p.k),ones(DensePoly{$M2,$T1},$d))")
				evaluate(p,x)
			end
		end
	end
end
