import Main.DensePolynomials: DensePoly, coordinates, evaluate
using ProgressMeter

max_d = 3
max_k = 10
datatypes = [Float64, Int, Rational{Int}, BigFloat][1:2]
@info "starting testing"
@time for T1 in datatypes
	@info "T1 = $T1"
	for d in 1:max_d
		@info "d = $d"
		for k in 1:max_k
			p = DensePoly{d,T1}(k)
			for i = 1:length(p.c)
				p.c[i] = one(T1)
			end
			for M2 in 1:max_d	
				x = ones(DensePoly{M2,T1},d)
				#println("evaluate(DensePoly{$d,$T1}($k),ones(DensePoly{$M2,$T1},$d))")
				evaluate(p,x)
			end	
		end
	end
end
