using PackageCompiler, DensePolynomials
snpfile = joinpath(dirname(pathof(DensePolynomials)), "..", "test", "write_precompile_functions.jl")
PackageCompiler.snoop("DensePolynomials", nothing, snpfile, "snpout.jl")
PackageCompiler.build_sysimg("./", "snpout.jl")
