function mul(p::DensePoly{M,T},q::DensePoly{M,T}) where {M,T<:Number}
    k = p.k+q.k
    m = M
    nm = fast_binomial(m+k,k) 
    sero = zero(T)
    f  = Vector{Int}(m)
    f1 = zeros(Int,m)
    f2 = zeros(Int,m)
    c  = zeros(T,nm)
    @inbounds for j = 1:q.o
        for i = 1:p.o
            for k = 1:m
                f[k] = f1[k] + f2[k]
            end
            idx = i + mul_offset(f1,f2,M)
            #idx = mono_rank_grlex(m, f)
            c[idx] += p.c[i] * q.c[j]
            unsafe_mono_next_grlex!(f2, m)
        end
        unsafe_mono_next_grlex!(f1, m)
        fill!(f2,sero)
    end
    return DensePoly{M,T}(sum(f),c)
end