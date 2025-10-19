
include("../src/DensePolynomials.jl")

using ProgressMeter
using BenchmarkTools
using Combinatorics

using FixedPolynomials
using StaticPolynomials
import DynamicPolynomials: @polyvar


maxN = 4
maxk = 10
denspolytimings = Matrix{Float64}(undef, maxN, maxk)
fixedpolytimings = Matrix{Float64}(undef, maxN, maxk)
staticpolytimings = Matrix{Float64}(undef, maxN, maxk)

for N in 1:maxN, k in 1:maxk
	println(N," ",k)
	_tp_x = @polyvar tx[1:N]
	tp_x = _tp_x[1]
	tp_p = 0.0*tp_x[1]
	d_p = Main.DensePolynomials.DensePoly{N,Float64}(k)
	d_x = Main.DensePolynomials.coordinates(Main.DensePolynomials.DensePoly{N,Float64},with_const=true)
	exponents = zeros(Int,N)
	idx = 1
	for i in 1:d_p.o
		c = rand()
		d_p.c[i] = c
		tp_p += c*foldl(*, map((x,y)->x^y, tp_x[1:N], exponents))
		DensePolynomials.unsafe_mono_next_grlex!(exponents, N)
	end
	ftp_p = FixedPolynomials.Polynomial(tp_p)
	stp_p = StaticPolynomials.Polynomial(tp_p)
	evalresdp = @benchmark DensePolynomials.evaluate($d_p,$(rand(Float64,N)))
	evalresfp = @benchmark FixedPolynomials.evaluate($ftp_p,$(rand(Float64,N)))
	evalressp = @benchmark StaticPolynomials.evaluate($stp_p,$(rand(Float64,N)))
	denspolytimings[N,k] = sum(evalresdp.times)/length(evalresdp.times)
	fixedpolytimings[N,k] = sum(evalresfp.times)/length(evalresfp.times)
	staticpolytimings[N,k] = sum(evalressp.times)/length(evalressp.times)
end

#println("TypedPolynomials")
#a = rand()
#println("eval @Float64")
#@benchmark tp_p($(tp_x[1]=>a), $(tp_x[2]=>a), $(tp_x[3]=>a), $(tp_x[4]=>a))
#println("eval @poly")
#@benchmark tp_p($(tp_x[1]=>tp_x[4]), $(tp_x[2]=>tp_x[1]), $(tp_x[3]=>tp_x[2]), $(tp_x[4]=>tp_x[3]))
#println("poly*poly")
#@benchmark $tp_p*$tp_p
#
#println("DensePolynomials")
#println("eval @Float64")
#@benchmark Main.DensePolynomials.evaluate($d_p,$(rand(Float64,N)))
#println("eval @poly")
#@benchmark Main.DensePolynomials.evaluate($d_p,$(d_x[[4,1,2,3]]))
#println("poly*poly")
#@benchmark $d_p*$d_p


##res = Main.DensePolynomials.DensePoly{N,Float64}(2*d_p.k)
##@btime Main.DensePolynomials.mul!($res, $d_p, $d_p)
#
#function tmpf()
#	@noinline for i = 1:1000
#		d_p*d_p
#	end
#end
#
#using ProfileView
#@profview tmpf()

#x = ones(DensePoly{N,Float64},N)
#x[1]*=d_x[3]
#x[2]*=d_x[1]
#x[3]*=d_x[2]
#@code_warntype evaluate(d_p,x)

#@code_warntype Main.DensePolynomials.fast_evaluate(d_p,x)


#str = Main.DensePolynomials.generate_horner_rule(3, 10)

#println(retstr)
