using LinearAlgebra
#include("polynomial.jl")

function getSpecimenPolynomial(specimenPoints::AbstractVector{Float64}, order::Int64)
    return getPolynomial(specimenPoints', order)
end

function getSpecimenPolynomial(specimenPoints::AbstractMatrix{Float64}, order::Int64)
    return getPolynomial(specimenPoints, order)
end

function getModelCoeffMatrix(specimens::AbstractVecOrMat{Float64}, specimenPoints::AbstractVecOrMat{Float64}, order::Int64)
    return getSpecimenPolynomial(specimenPoints, order)\specimens
end

function getWeightedModelCoeffMatrix(specimens::AbstractVecOrMat{Float64}, specimenPoints::AbstractVecOrMat{Float64}, 
    weightMatrix::AbstractMatrix{Float64}, order::Int64)
    P = getSpecimenPolynomial(specimenPoints, order)
    return (P'*weightMatrix*P)\(P'*weightMatrix*specimens)
end

function getRidgeModelCoeffMatrix(specimens::AbstractVecOrMat{Float64}, specimenPoints::AbstractVecOrMat{Float64}, order::Int64, λ::Float64)
    P = getSpecimenPolynomial(specimenPoints, order)
    PtP = P' * P
    return (PtP .+ λ*one(PtP))\(P'*specimens)
end

"""Function that return Coefficients created out for the error model E = ||W(𝐏(x_a) β - f)||² + λ P(x_b) β
where x_a are sample points and x_b are points where a condition has to be satisfied."""

function getLinearWeighetedLsConstrainedCoeffs(specimens::AbstractVecOrMat{Float64}, specimenPoints::AbstractVecOrMat{Float64}, 
    weightMatrix::AbstractMatrix{Float64}, lagrangePointSpecimens::AbstractVecOrMat{Float64}, 
    lagrangePoints::AbstractVecOrMat{Float64}, order::Int64)

    P = getSpecimenPolynomial(specimenPoints, order)
    Pc = getSpecimenPolynomial(lagrangePoints, order)
    W = weightMatrix
    WP = W*P
    lβ = size(P, 2)
    lλ = size(lagrangePointSpecimens, 1)
    M = zeros(lβ+lλ, lβ+lλ)
    M[1:lβ, 1:lβ] .= 2 .* WP' * WP
    b = zeros(lβ+lλ, size(specimens, 2))
    b[1:lβ, :] .= 2 .* WP'*W*specimens
    if lλ > 0
        M[lβ+1:lβ+lλ, 1:lβ] .= Pc
        b[1+lβ:lβ+lλ, :] .= lagrangePointSpecimens
    end
    #println("M = ")
    #display(Symmetric(M, :L))
    βλc = Symmetric(M, :L)\b
    return @view βλc[1:lβ, :]
end

function getPolyRegressionOutput(newPoints::AbstractVector{Float64}, coeffMatrix::AbstractVecOrMat{Float64}, order::Int64)
    r = getPolynomial(newPoints, order)*coeffMatrix
    sizeCoeffMatrix = size(coeffMatrix)
    try
        if sizeCoeffMatrix[2] == 1
            return r[1]  #is a scalar
        elseif sizeCoeffMatrix[2] <=3
            return reshape(r, sizeCoeffMatrix[2])
        elseif sizeCoeffMatrix[2] <=9
            sqrtSize = Int64(sqrt(sizeCoeffMatrix[2]))
            return reshape(r, sqrtSize, sqrtSize)
        elseif sizeCoeffMatrix[2] <=81
            root4 = Int64(sizeCoeffMatrix[2]^0.25)
            return reshape(r, root4, root4, root4, root4)
        end
    catch
        error("Cannot reshape resulting vector after regression with coeffMatrix column size $(sizeCoeffMatrix[2])")
    end
end

#=function getActivePenalties(gvals::AbstractVector{Float64}, g_greater_0s_Original::Array{Int64})
    #λlength = 0
    g_greater_0s = Int64[]
    for i ∈ 1:length(gvals)
        if gvals[i] > 0.0
            #λlength += 1
            push!(g_greater_0s, i)
        end
    end
    if length(g_greater_0s) > 0
        return g_greater_0s
    elseif length(g_greater_0s_Original) > 0
        #return [g_greater_0s_Original[1]] #at least 1 lagrange stays
        return [argmax(gvals)]
    end
    return g_greater_0s
end

function λc∇²g(∇²g::Function, λc::AbstractVector{Float64}, β::AbstractVecOrMat{Float64}, g_greater_0s::Array{Int64})
    length_β = length(β)
    λHess_g = zeros(length_β, length_β)
    Hess_g = ∇²g(β)

    for i ∈ 1:length_β
        for j ∈ 1:length_β
            s = 0.0
            c = 1
            for a ∈ g_greater_0s
                s += λc[c]*Hess_g[a,i,j]
                c += 1
            end
            λHess_g[i,j] = s
        end
    end
    return λHess_g
end

function getModelCoeffMatrixKkt(specimens::AbstractVecOrMat{Float64}, specimenPoints::AbstractVecOrMat{Float64}, order::Int64, 
    g::Function, ∇g::Function, ∇²g::Function)

    P = getSpecimenPolynomial(specimenPoints, order)
    
    #initial approximation
    β = P\specimens
    gActual = g(β)
    println("gActual = $gActual")
    g_greater_0s = Int64[]
    g_greater_0s = getActivePenalties(gActual, g_greater_0s)
    println("g_greater_0s = $g_greater_0s")
    _g = @view gActual[g_greater_0s]
    grad_g_Actual = ∇g(β)
    grad_g = @view grad_g_Actual[g_greater_0s, :]
    length_β = length(β)
    
    λ_actual = zero(gActual) .+ 1.0
    λ = @view λ_actual[g_greater_0s]
    length_λ = length(λ)
    #=v_actual = zeros(length_β+ length(gActual))
    v = @view v_actual([collect(1:length_β)..., g_greater_0s...])
    v[1:length_β] .= β
    v[length_β+1:length_β+length_λ] .= λ=#
    δv = zeros(length_β + length_λ)
    ###
    
    #minimization function
    ∇E(βc, λc) = begin
        #println("grad_g = ")
        #display(grad_g)
        return vcat((2 .* P' * (P * βc .- specimens) + grad_g'*λc), _g)
    end

    #hessain function
    𝐇E(βc, λc) = begin
        #J21 = grad_g
        lβ = length(βc)
        lλ = length(λc)
        J = zeros(lβ+lλ, lβ+lλ)
        J[1:lβ, 1:lβ] .= 2 .* P' * P + λc∇²g(∇²g, λc, β, g_greater_0s)
        #J[1:lβ, 1+lβ:lβ+lλ] = J21'
        J[lβ+1:lβ+lλ, 1:lβ] .= grad_g
        return Symmetric(J, :L)
    end
    
    grad_E = ∇E(β, λ)
    while (norm(grad_E) > 1e-8 || norm(δv) > 1e-8)
        δv = 𝐇E(β, λ)\grad_E
        β .-= δv[1:length_β]
        λ .-= δv[length_β+1:length_β+length_λ]
        P .= getSpecimenPolynomial(specimenPoints, order)
        #println("grad_E = ")
        #display(grad_E)
        #println("δv = $δv")

        #re-initializations
        gActual = g(β)
        println("gActual = $gActual")
        g_greater_0s = getActivePenalties(gActual, g_greater_0s)
        println("g_greater_0s = $g_greater_0s")
        _g = @view gActual[g_greater_0s]
        grad_g_Actual = ∇g(β)
        grad_g = @view grad_g_Actual[g_greater_0s, :]
        length_β = length(β)
        λ = @view λ_actual[g_greater_0s]
        length_λ = length(λ)
        grad_E = ∇E(β, λ)
    end
    return β
end =#
