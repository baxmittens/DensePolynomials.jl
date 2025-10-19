#function string(p::DensePoly{M,T}) where {M,T<:Number}
#    str = ""
#     _round(c::T) where {T<:AbstractFloat} = round(Float64(c),3)
#     _round(c::T) where {T<:Integer} = c
#    if M > 0
#        uno = one(T)
#        sero = zero(T) 
#        _sign(c) = c > 0 ? " +" : " -"
#        _coeff(c,neutral) = c == neutral ? "" : "$(_round(c))"
#        _exp(αᵢ) = αᵢ > 1 ? "^$(αᵢ)" : ""
#        literals(α) = foldl(*,"",["x_$(i)$(_exp(αᵢ))" for (i,αᵢ) in filter(x->x[2]!=zero(T),enumerate(α))])
#        signed_coeff(c,neutral) = _sign(c)*" "*_coeff(abs(c),neutral)
#        ranks_and_coeffs = reverse(collect(filter(x->x[2]!=zero(T),enumerate(p.c))))
#        if length(ranks_and_coeffs) > 0
#            i1 = ranks_and_coeffs[1][1]
#            c1 = ranks_and_coeffs[1][2]
#            x = literals(mono_unrank_grlex(M,i1))
#            str *= c1 < 0 ? "-" : ""
#            str *= _coeff(abs(c1),uno)*"$x"
#            for (i,c) in ranks_and_coeffs[2:end-1]
#                x = literals(mono_unrank_grlex(M,i))
#                str *= signed_coeff(c,uno)*"$x"
#            end
#            ie = ranks_and_coeffs[end][1]
#            ce = ranks_and_coeffs[end][2]
#            if length(ranks_and_coeffs) > 1 || ie == 1
#                x = literals(mono_unrank_grlex(M,ie))
#                str *= signed_coeff(ce,ie==1 ? sero : uno)*"$x"
#            end
#        else
#            str *= "$(_round(zero(T)))"
#        end
#    else
#        str *= "$(_round(p.c[1]))"
#    end
#    return str
#end

function _sign(c,i)
    ret = ""
    if i == 1
        if c < 0
            ret*="-"
        end
    else
        if c < 0
            ret *= " - "
        else
            ret *= " + " 
        end
    end
    return ret
end

function literals(α)
    str = ""
    for (i,αᵢ) in enumerate(α)
        if αᵢ != 0
            str*="x"*get_unicode_subscript(string(i))
            if αᵢ > 1
                str *= get_unicode_superscript(string(αᵢ))
            end
        end
    end
    return str
end
#import Iterators.filter
function string(p::DensePoly{M,T}) where {M,T<:Number}
    str = ""
    _round(c::T) where {T<:AbstractFloat} = round(Float64(c),digits=3)
    _round(c::T) where {T<:Integer} = c
    if M > 0
        uno = one(T)
        sero = zero(T) 
        #ranks_and_coeffs = reverse(collect(Iterators.filter(x->x[2]!=zero(T),enumerate(p.c))))
        tmp = collect(enumerate(p.c))
        tmpinds = findall(x->x[2]!=zero(T),tmp)
        ranks_and_coeffs = reverse(tmp[tmpinds])
        if length(ranks_and_coeffs) > 0
            for (n,(i,c)) in enumerate(ranks_and_coeffs)
                x = literals(mono_unrank_grlex(M,i))
                str*=_sign(c,n)*string(_round(abs(c)))*x
            end
        else
            str *= "$(_round(zero(T)))"
        end
    else
        str *= "$(_round(p.c[1]))"
    end
    return str
end

function show(io::IO, p::DensePoly)
    print(io, typeof(p))
    print(io, '(')
    print(io, string(p))
    print(io, ')')
end

#function showcompact(io::IO, p::DensePoly)
#    print(io, string(p))
#end